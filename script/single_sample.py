import argparse
import subprocess

from hash_checks import hash_checks
from geno_header import geno_header
from nick_hash_file import ind_hash, snp_hash
from pathlib import Path

# extract single individual from ind_filename and put it into output_filename
def individual_index(ind_filename, output_filename, single_id):
	with open(ind_filename) as f:
		for index, line in enumerate(f):
			identifier, sex, group = line.strip().split()
			if single_id == identifier:
				with open(output_filename, 'w') as out:
					print(line, end='', file=out)
				return index
		raise ValueError(f'{single_id} not found in individuals file')

def extract_single_sample_stem(input_stem, output_stem, single_id, geno_single_exec, input_geno_extension='geno'):
	input_stem_str = str(input_stem)
	output_stem_str = str(output_stem)
	input_ind = input_stem_str + '.ind'
	input_geno = input_stem_str + '.' + input_geno_extension
	print(input_geno) 
	output_ind = output_stem_str + '.ind'
	output_geno = output_stem_str + '.geno'

	index = individual_index(input_ind, output_ind, single_id)
	print(index)
	individuals_hash = ind_hash(output_ind)
	subprocess.run([str(geno_single_exec), input_geno, str(index), output_geno], check=True)
	geno_header(output_geno, individual_hash=individuals_hash)

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Extract a single sample from a genotype file. ")

	parser.add_argument('-s', '--single_id', help='Individual identifier from .ind file', required=True)
	parser.add_argument('-i', '--input_stem', help='Stem of genotype and ind file', required=True)
	parser.add_argument('-o', '--output_stem', help='Stem of genotype and ind file', required=True)
	parser.add_argument('-e', '--geno_single_exec', help='geno_single executable', default=Path(__file__).resolve().parent.parent / 'geno_single') # executable is up one level
	parser.add_argument('-x', '--hash_ignore', action='store_true', help='skip ind and snp hash checks')
	parser.add_argument('-t', '--tgeno', action='store_true', help='use tgeno extension instead of geno for input')

	args = parser.parse_args()

	input_geno_extension = 'tgeno' if args.tgeno else 'geno'
	if not args.hash_ignore:
		hash_checks(args.input_stem + '.' + input_geno_extension, args.input_stem + '.ind', args.input_stem + '.snp')

	extract_single_sample_stem(args.input_stem, args.output_stem, args.single_id, args.geno_single_exec, input_geno_extension)

