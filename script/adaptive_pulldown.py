import argparse
from collections import OrderedDict
from pathlib import Path
import subprocess
import sys
from time import sleep

from link_identical_files import link_identical_files
from read_group_categories import read_group_categories

# Defaults for paths specific to the Reich Lab environment.
# These are only applied when --reich_lab_defaults is set.
REICH_LAB_DEFAULTS = {
	'snp': '/n/groups/reich/matt/pipeline/static/twist_plus.v6.snp',
	'ref': '/n/groups/reich/matt/pipeline/static/hs37d5.fa',
	'polymask': '/n/groups/reich/matt/pipeline/static/reference/1Kpoly.fa',
}

def index_bam(samtools, bam_path):
	# if there is an existing bam index, use it
	index_path = Path(str(bam_path) + '.bai')
	if index_path.exists():
		return
	# otherwise index the bam
	else:
		subprocess.run([samtools, 'index', bam_path], check=True)
		
def check_for_file(named_paths):
	for name, path in named_paths.items():
		if path is not None and not Path(path).is_file():
			raise FileNotFoundError(f'--{name} file not found: {path}')

# Create single parameters file for Nick's histmake, damagescore, and pullit programs. 
# combine command line arguments with the parameter file
def create_parameters_file(identifier, output_directory, read_groups_file, args):
	output_parameter_file = Path(output_directory) / f'{identifier}.parameters'
	bam_path = Path(args.bam).resolve()
	# args.bam, args.snp, args.sym_threshold, args.snp_lists, args.extension, args.mt
	parameters = OrderedDict()
	parameters['GENETICID'] = identifier
	parameters['OUTPUT'] = output_directory
	parameters['ALIGNMENTFILEDIRECTORY'] = bam_path.parent
	parameters['ALIGNMENTFILENAME'] = bam_path.name
	parameters['bamname'] = 'ALIGNMENTFILEDIRECTORY/ALIGNMENTFILENAME'
	if not args.skip_pullit:
		parameters['SNPSET'] =  Path(args.snp).resolve()
	parameters['ALIGNMENTEXTENSION'] = args.extension
	parameters['referencefile'] = Path(args.ref).resolve()
	
	if args.mt:
		parameters['chrom'] = 90 # Nick's magic number for MT
		parameters['polymask'] = 'NO'
	else:
		if args.y_only:
			parameters['chrom'] = 24
		parameters['maxchrom'] = 24 # human autosomes 1-22, X, Y
		if args.no_polymask:
			parameters['polymask'] = 'NO'
		else:
			parameters['polymask'] = 'YES'
			parameters['polymaskfile'] = Path(args.polymask).resolve()
	
	if args.histfilename:
		parameters['histfilename'] = Path(args.histfilename).resolve()
	else:
		parameters['histfilename'] = 'OUTPUT/GENETICID.hist'
	
	if args.snp_lists:
		parameters['snppanellistname'] = Path(args.snp_lists).resolve()
	parameters['adaptthresh'] = args.sym_threshold
	if read_groups_file is not None:
		parameters['rgcats'] = read_groups_file
		
	if not args.skip_damagescore:
		parameters['pullitbam'] = 'GENETICID.ALIGNMENTEXTENSION'
	parameters['readbam'] = args.readbam
	parameters['outputformat'] = args.outputformat
	
	with open(output_parameter_file, 'w') as f:
		for label, value in parameters.items():
			print(f'{label}:\t{value}', file=f)
		# include parameter file contents
		with open(args.parameters) as parameters_to_include:
			for line in parameters_to_include:
				print(line, end='', file=f)

	return parameters, output_parameter_file

# Nick's parameter files use macros. Apply these to parameter s to yield end value. 
def parameters_substitutions(parameters, s):
	for label, value in parameters.items():
		if label in s:
			s = s.replace(label, value)
	return s

def create_individual_file(output_filename, individual_name, sex, group_id):
	with open(output_filename, 'w') as f:
		print('\t'.join([individual_name, sex, group_id]), file=f)

def run_external(executable_name, executable_directory, identifier, parameter_file, directory, additions=[]):
	executable = str(Path(executable_directory) / executable_name)

	log_path = Path(directory) / (f'{identifier}.{executable_name}.log')
	with open(str(log_path), 'w') as log:
		command_array = [executable, '-p', parameter_file]
		if len(additions) > 0:
			command_array += additions
		subprocess.run(command_array, check=True, stdout=log)
	return log_path

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="""Run histmake, damagescore, and pullit for a bam file. 
This uses 3 directories:
1. executable (exe): The histmake, damagescore, and pullit binaries are here. 
2. working: Temporary files are created here: parameters, initial ind. Each pulldown should have its own working directory because the parameters_from_python file is included. 
3. output: log files, histogram and geno, ind, snp files go here.
 """)

	ind_group = parser.add_mutually_exclusive_group(required=True)
	ind_group.add_argument('--ind_file', help='Individual file for pulldown. Other option is to specify ind, sex, group_id contents separately.')
	ind_group.add_argument('-i', '--ind', help="individual name, probably the genetic ID")
	parser.add_argument('-s', '--sex', default='U', choices=['M', 'F', 'U'], help='Relevant for pulldown on sex chromosome. Ignored if using ind file. ')
	parser.add_argument('-g', '--group_id', default='default', help='Ignored if using ind file')

	parser.add_argument('-b', '--bam', required=True, help='Alignment file containing reads. Format can also be cram.')
	parser.add_argument('--extension', default='bam', choices=['bam', 'cram'], help='Format of damage score output alignment file.')
	parser.add_argument('--exe', help=f"path to directory containing executables", default=Path(__file__).resolve().parent.parent)
	parser.add_argument('-d', '--reich_lab_defaults', action='store_true', help=f"Use Reich Lab default paths for --snp, --ref, and --polymask when these are not provided: {REICH_LAB_DEFAULTS}")
	parser.add_argument('--snp', help="SNP file for pulldown. Required (unless --reich_lab_defaults) when running pullit.")
	parser.add_argument('--snp_lists', help="Two column file containing SNP panel names in the first column and SNP files in the second column. These files should be subsets of the SNP file for pulldown. Coverage is computed for these SNP sets in addition to the main set.")
	parser.add_argument('-p', '--parameters', help="parameter file", default=(Path(__file__).resolve().parent/'parameters_common'))
	parser.add_argument('-t', '--sym_threshold', type=float, default=0.02, help="This is the adaptive pulldown parameter that replaces hard mapping quality and base quality filtering")
	parser.add_argument('--read_groups', help="Supply a file input with two columns. First column is read group ID. Second column is 0-indexed integer for read group category. Read groups with the same index are combined for histmake. These categories should correspond to library strand type and UDG treatment.")
	parser.add_argument('--samtools', default='samtools', help="path to samtools executable for indexing bams")
	parser.add_argument('--readbam', default=Path(__file__).resolve().parent.parent / 'readbam', help="path to readbam utility")
	parser.add_argument('--delay', type=int, default=10, help="Delay for problems with pullit SNP file output in seconds. This attempts to allow file write to complete before reading.")
	
	parser.add_argument('-r', '--ref', help="reference genome. Required unless --reich_lab_defaults.")
	parser.add_argument('--polymask', help="polymask to mask out genome positions with known variation. Required unless --reich_lab_defaults, --no_polymask, or --mt.")
	parser.add_argument('--no_polymask', action='store_true', help="Do not use a polymask. This results in worse error estimation and is not recommended.")
	chrom_group = parser.add_mutually_exclusive_group()
	chrom_group.add_argument('--mt', action='store_true', help="Run only on MT chromosome without polymask. Nick's software uses chrom: 90")
	chrom_group.add_argument('--y_only', action='store_true', help="Run only on Y chromosome.")

	parser.add_argument('--skip_histmake', action='store_true', help='do not run histmake')
	parser.add_argument('--histfilename', help='Provide the prerun histmake output. Implies skip_histmake')
	parser.add_argument('--skip_damagescore', action='store_true', help='do not run damagescore')
	parser.add_argument('--skip_pullit', action='store_true', help='do not run pullit')
	parser.add_argument('--skip_pullit_damage_restricted', action='store_true', help='If running pullit, do not run additional damage-restricted')
	parser.add_argument('-o', '--output', default='./pulldown', help="output directory for log files and genotype files.")
	parser.add_argument('--bam_pulldown_dir', action='store_true', help="Create a new pulldown directory in same directory as bam, with bam.pulldown_<output>")
	parser.add_argument('--outputformat', default='transpose_packed', choices=['eigenstrat', 'packedancestrymap', 'transpose_packed', 'packedped'], help="Format for genotype files from pullit")

	args = parser.parse_args()

	# Apply Reich Lab defaults for any of these paths not provided on the command line.
	# Skip polymask when --no_polymask is set, since it will not be used.
	if args.reich_lab_defaults:
		for name, default in REICH_LAB_DEFAULTS.items():
			if name == 'polymask' and args.no_polymask:
				continue
			if getattr(args, name) is None:
				setattr(args, name, default)

	# Without --reich_lab_defaults, these options have no defaults and must be supplied when they are used.
	required_if_used = [('ref', args.ref)] # reference is always used
	if not args.skip_pullit:
		required_if_used.append(('snp', args.snp))
	missing = [name for name, value in required_if_used if value is None]
	if missing:
		parser.error('the following options are required (or use --reich_lab_defaults): '
			+ ', '.join(f'--{name}' for name in missing))
	if not args.mt and not args.no_polymask and args.polymask is None:
		parser.error('one of --polymask, --no_polymask, or --reich_lab_defaults is required')

	# individual info comes either from command line inputs, or file
	if args.ind:
		ind = args.ind
		sex = args.sex
		group_id = args.group_id
	else: # from file
		with open(args.ind_file) as f:
			ind, sex, group_id = f.readline().strip().split(maxsplit=2)

	check_for_file({'bam': args.bam, 'ref': args.ref})
	if not args.mt and not args.no_polymask:
		check_for_file({'polymask': args.polymask})
	if not args.skip_pullit:
		check_for_file({'snp': args.snp, 'snp_lists': args.snp_lists})
	
	index_bam(args.samtools, args.bam)

	if args.bam_pulldown_dir:
		# create a directory in the same directory as the bam file for saving pulldown outputs
		pulldown_output_dir = args.bam + f'.pulldown_{args.output}'
	else:
		pulldown_output_dir = args.output
	print(f'Creating {str(pulldown_output_dir)}', file=sys.stderr)
	Path(pulldown_output_dir).mkdir(mode=0o755, parents=False, exist_ok=True)

	# read group categories
	if args.read_groups: # user input
		read_groups_file = args.read_groups
	else: # from bam file
		read_groups_file = f'{ind}.read_group_categories'
		# if there are no read groups, then adaptive pulldown will simply use all reads
		if read_group_categories(args.bam, read_groups_file) == 0:
			read_groups_file = None

	parameters, parameter_filepath = create_parameters_file(ind, pulldown_output_dir, read_groups_file, args)
	# normal
	create_individual_file(f'{ind}.ind', ind, sex, group_id)
	# damage restricted
	create_individual_file(f'{ind}_d.ind', ind + '_d', sex, group_id)

	if not args.skip_histmake and args.histfilename is None:
		histmake_log = run_external('histmake', args.exe, ind, parameter_filepath, pulldown_output_dir)
		histmake_filename = parameters_substitutions(parameters, parameters['histfilename'])
	if not args.skip_damagescore:
		damagescore_log = run_external('damagescore', args.exe, ind, parameter_filepath, pulldown_output_dir)
		pullitbam_filename = parameters_substitutions(parameters, parameters['pullitbam'])

	output_path = Path(pulldown_output_dir)
	if not args.skip_pullit:
		# these are the expected SNP file outputs
		normal_snps = output_path / f'{ind}.snp'
		damage_restricted_snps = output_path / f'{ind}_d.snp'
		# if the snp files have already been replaced by symlinks, remove them to prevent overwriting input file
		if normal_snps.is_symlink():
			normal_snps.unlink()
		pullit_log = run_external('pullit', args.exe, ind, parameter_filepath, pulldown_output_dir)
		snp_files_to_link = [normal_snps]

		if not args.skip_pullit_damage_restricted:
			if damage_restricted_snps.is_symlink():
				damage_restricted_snps.unlink()
			pullit_damage_log = run_external('pullit', args.exe, ind + '_d', parameter_filepath, pulldown_output_dir, ['-t', 'damage'])
			snp_files_to_link += [damage_restricted_snps]

		# pullit can complain about not being able to write to the snp file
		# which is unusual because the SNP file should have completed writing before we try to replace with symlink
		# sleep for a short time to try to prevent this out-of-order behavior
		sleep(args.delay)
		# reduce space for duplicate SNP files
		link_identical_files(Path(args.snp).resolve(), snp_files_to_link)
		
	outputs = [ind, output_path.resolve(), 
			histmake_log.name if not args.skip_histmake and not args.histfilename else '', 
			damagescore_log.name if not args.skip_damagescore else '', 
			pullit_log.name if not args.skip_pullit else '', 
			pullit_damage_log.name if (not args.skip_pullit and not args.skip_pullit_damage_restricted) else '', 
			normal_snps.stem if not args.skip_pullit else '', 
			damage_restricted_snps.stem if (not args.skip_pullit and not args.skip_pullit_damage_restricted) else '', 
			histmake_filename if not args.skip_histmake and not args.histfilename else '', 
			pullitbam_filename if not args.skip_damagescore else '']
	anno_file_values = [str(x) for x in outputs]
	print('\t'.join(anno_file_values))
