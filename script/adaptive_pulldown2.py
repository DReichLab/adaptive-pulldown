import argparse
import re
from pathlib import Path
import subprocess
import sys
import os

PRGMS_EXE = {
	'HISTMAKE' : 'histmake',
	'DAMAGESCORE' : 'damagescore',
	'PULLIT' : 'pullit',
	'MERGE' : 'multimerge'
}
DEFAULT_PARS = 'base_pars'
PRGMS_ADDTL_PARS = {
	'HISTMAKE' : 'histmake_pars',
	'DAMAGESCORE' : 'damagescore_pars',
	'PULLIT' : 'pullit_pars',
	'MERGE' : 'merge_pars'
}

def create_individual_file(output_filename, individual_name, sex, group_id):
	with open(output_filename, 'w') as f:
		print('\t'.join([individual_name, sex, group_id]), file=f)

def run_external(executable_name, executable_directory, parameter_file, directory):
	executable = str(Path(args.exe) / executable_name)

	log_path = Path(directory) / (executable_name + '.log')
	with open(str(log_path), 'w') as log:
		subprocess.run([executable, '-p', parameter_file], check=True, stdout=log)

def run_merge(pars):
	pass

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="run adaptive pulldown for a defined sample")

	parser.add_argument('-i', '--ind', required=True, help="individual name", type=str)
	parser.add_argument('-s', '--sex', default='U', choices=['M', 'F', 'U'], type=str)
	parser.add_argument('-g', '--group_id', type=str)
	parser.add_argument('-b', '--bam', required=True, type=str)
	parser.add_argument('-d', '--damage_bam_dir', default='', type=str, help="path to save damagescore-marked bams to. If not set, bams are not retained.")
	parser.add_argument('--udg', nargs='+', help="explicit per-RG UDG treatment string -- space delimited and must match number and order of RGs", default=[])
	parser.add_argument('--exe', help=f"path to directory containing {', '.join(PRGMS_EXE.keys())} executables", default='../')
	parser.add_argument('--base_pars', help=f"path to directory containing {DEFAULT_PARS} and {', '.join(PRGMS_ADDTL_PARS.keys())} par files", default='./')
	parser.add_argument('-o', '--output', default='.', help="output directory for log files and ")
	parser.add_argument('-j', '--picard_jar', default='/n/groups/reich/matt/pipeline/static/picard-v2.17.10.jar', help="Picard jar file for cleaning and compressing bams")
	#parser.add_argument("pars", metavar="![PRGM,PRGM]PARAM=VALUE", nargs='*')

	args = parser.parse_args()

	if not os.path.isfile(args.bam):
		raise FileNotFoundError(f"source bam, {args.bam}, not found!")

	# create a directory in the same directory as the bam file for saving pulldown outputs
	pulldown_output_dir = Path(args.bam + '.pulldown').mkdir(mode=0o755, parents=False, exist_ok=True)
	
	create_individual_file('this.ind', args.ind, args.sex, args.group_id)
	histmake_parameter_file = str(Path(args.base_pars) / 'histmake_pars')
	run_external('histmake', args.exe, histmake_parameter_file, args.output)

	damage_score_parameter_file = str(Path(args.base_pars) / 'damagescore_pars')
	run_external('damagescore', args.exe, damage_score_parameter_file, args.output)

	pullit_parameter_file = str(Path(args.base_pars) / 'pullit_pars')
	run_external('pullit', args.exe, pullit_parameter_file, args.output)
