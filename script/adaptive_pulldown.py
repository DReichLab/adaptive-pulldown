import argparse
import re
from pathlib import Path
import shutil
import subprocess
import sys
from time import sleep
import os

from link_identical_files import link_identical_files
from read_group_categories import read_group_categories

def index_bam(samtools, bam_path):
	# if there is an existing bam index, use it
	index_path = Path(str(bam_path) + '.bai')
	if index_path.exists():
		return
	# otherwise index the bam
	else:
		subprocess.run([samtools, 'index', bam_path], check=True)

# put all parameters files in the same location, so include works 
def copy_parameters_to_working(parameters_directory):
	for filename in ['parameters_common', 'parameters_histmake', 'parameters_damagescore', 'parameters_pullit_common', 'parameters_pullit_normal', 'parameters_pullit_damagerestricted']:
		try:
			shutil.copyfile(str(Path(parameters_directory) / filename), filename) 
		except FileExistsError:
			pass

PARAMETERS_UNIQUE = 'parameters_unique'
def create_parameters_unique(identifier, output_directory, bam_str, snp_file, sym_threshold, read_groups_file, snp_lists, extension):
	bam_path = Path(bam_str)
	with open(PARAMETERS_UNIQUE, 'w') as f:
		print(f'GENETICID:\t{identifier}', file=f)
		print(f'OUTPUT:\t{output_directory}', file=f)
		print(f'ALIGNMENTFILEDIRECTORY:\t{bam_path.parent}', file=f)
		print(f'ALIGNMENTFILENAME:\t{bam_path.name}', file=f)
		print(f'SNPSET:\t{Path(snp_file).resolve()}', file=f)
		print(f'ALIGNMENTEXTENSION:\t{extension}', file=f)
		if snp_lists:
			print(f'snppanellistname:\t{snp_lists}', file=f)
		print(f'adaptthresh:\t{sym_threshold}', file=f)
		if read_groups_file is not None:
			print(f'rgcats:\t{read_groups_file}', file=f)

def create_individual_file(output_filename, individual_name, sex, group_id):
	with open(output_filename, 'w') as f:
		print('\t'.join([individual_name, sex, group_id]), file=f)

def run_external(executable_name, executable_directory, identifier, parameter_file, directory):
	executable = str(Path(executable_directory) / executable_name)

	log_path = Path(directory) / (f'{identifier}.{executable_name}.log')
	with open(str(log_path), 'w') as log:
		subprocess.run([executable, '-p', parameter_file], check=True, stdout=log)
	return log_path

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="""Run histmake, damagescore, and pullit for a bam file. 
This uses 3 directories
executable (exe): The histmake, damagescore, and pullit binaries are here
working: Temporary files are created here: parameters, initial ind. Each pulldown should have its own working directory because the parameters_unique file is included. 
output: log files, histogram and geno, ind, snp files go here
 """)

	ind_group = parser.add_mutually_exclusive_group(required=True)
	ind_group.add_argument('--ind_file', help='Individual file for pulldown. Other option is to specify ind, sex, group_id contents separately.')
	ind_group.add_argument('-i', '--ind', help="individual name, probably the genetic ID")
	parser.add_argument('-s', '--sex', default='U', choices=['M', 'F', 'U'], help='Relevant for pulldown on sex chromosome. Ignored if using ind file. ')
	parser.add_argument('-g', '--group_id', default='default', help='Ignored if using ind file')

	parser.add_argument('-b', '--bam', required=True, help='Alignment file containing reads. Format can also be cram.')
	parser.add_argument('--extension', default='bam', choices=['bam', 'cram'], help='Format of damage score output alignment file.')
	parser.add_argument('--exe', help=f"path to directory containing executables", default=Path(__file__).resolve().parent.parent)
	parser.add_argument('--snp', help="SNP file for pulldown", default='/n/groups/reich/matt/pipeline/static/twist_plus.v6.snp')
	parser.add_argument('--snp_lists', help="Two column file containing SNP panel names in the first column and SNP files in the second column. These files should be subsets of the SNP file for pulldown. Coverage is computed for these SNP sets in addition to the main set.", default='/n/groups/reich/matt/pipeline/static/snp_subsets_for_coverage')
	parser.add_argument('-p', '--parameters', help="directory containing parameter files", default=(Path(__file__).resolve().parent/'parameters'))
	#parser.add_argument('-j', '--picard_jar', default='/n/groups/reich/matt/pipeline/static/picard-v2.17.10.jar', help="Picard jar file for cleaning and compressing bams") # TODO add cleaning and compression
	parser.add_argument('-t', '--sym_threshold', type=float, default=0.02, help="This is the adaptive pulldown parameter that replaces hard mapping quality and base quality filtering")
	parser.add_argument('--read_groups', help="Supply a file input with two columns. First column is read group ID. Second column is 0-indexed integer for read group category. Read groups with the same index are combined for histmake. These categories should correspond to library strand type and UDG treatment.")
	parser.add_argument('--samtools', default='samtools', help="path to samtools executable for indexing bams")

	parser.add_argument('--damage_score_bam_available', action='store_true', help='Damage score bam and histogram are available, so skip histmake and damagescore')
	parser.add_argument('--skip_pullit', action='store_true', help='run histmake and damagescore only and skip pullit')
	parser.add_argument('-o', '--output', default='./pulldown', help="output directory for log files and genotype files.")
	parser.add_argument('--bam_pulldown_dir', action='store_true', help="Create a new pulldown directory in same directory as bam, with bam.pulldown_<output>")

	args = parser.parse_args()

	# individual info comes either from command line inputs, or file
	if args.ind:
		ind = args.ind
		sex = args.sex
		group_id = args.group_id
	else: # from file
		with open(args.ind_file) as f:
			ind, sex, group_id = f.readline().strip().split(maxsplit=2)

	if not os.path.isfile(args.bam):
		raise FileNotFoundError(f"source bam, {args.bam}, not found!")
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

	create_parameters_unique(ind, pulldown_output_dir, args.bam, args.snp, args.sym_threshold, read_groups_file, args.snp_lists, args.extension)
	# normal
	create_individual_file(f'{ind}.ind', ind, sex, group_id)
	# damage restricted
	create_individual_file(f'{ind}_d.ind', ind + '_d', sex, group_id)

	copy_parameters_to_working(args.parameters)

	if not args.damage_score_bam_available:
		histmake_log = run_external('histmake', args.exe, ind, 'parameters_histmake', pulldown_output_dir)
		damagescore_log = run_external('damagescore', args.exe, ind, 'parameters_damagescore', pulldown_output_dir)

	if not args.skip_pullit:
		output_path = Path(pulldown_output_dir)
		# these are the expected SNP file outputs
		normal_snps = output_path / f'{ind}.snp'
		damage_restricted_snps = output_path / f'{ind}_d.snp'
		# if the snp files have already been replaced by symlinks, remove them to prevent overwriting input file
		if normal_snps.is_symlink():
			normal_snps.unlink()
		if damage_restricted_snps.is_symlink():
			damage_restricted_snps.unlink()

		pullit_log = run_external('pullit', args.exe, ind, 'parameters_pullit_normal', pulldown_output_dir)
		pullit_damage_log = run_external('pullit', args.exe, ind + '_d', 'parameters_pullit_damagerestricted', pulldown_output_dir)

		# pullit can complain about not being able to write to the snp file
		# which is unusual because the SNP file should have completed writing before we try to replace with symlink
		# sleep for a short time to try to prevent this out-of-order behavior
		sleep(10)
		# reduce space for duplicate SNP files
		link_identical_files(Path(args.snp).resolve(), [normal_snps, damage_restricted_snps])

		# outputs for collation
		anno_file_values = [str(x) for x in [ind, output_path.resolve(), histmake_log.name, damagescore_log.name, pullit_log.name, pullit_damage_log.name, normal_snps.stem, damage_restricted_snps.stem]]
		print('\t'.join(anno_file_values))
