import argparse
import subprocess
import tempfile
from pathlib import Path

def buildParFile(fileName, _input, _output, _format, hashCheck = False):
	"""Builds parameter file for convertf"""
	parFileText = f'''genotypename:    {_input}.geno
		              snpname:         {_input}.snp
		              indivname:       {_input}.ind
		              outputformat:    {_format}
		              genotypeoutname: {_output}.geno
		              snpoutname:      {_output}.snp
		              indivoutname:    {_output}.ind'''
	if not hashCheck:
		parFileText += f'\nhashcheck:       NO'

	with open(fileName, 'w') as f:
		f.write(parFileText)

def convertf(executable_directory, input_stem, output_stem, geno_format):
	executable = Path(executable_directory) / 'convertf'
	with tempfile.TemporaryDirectory() as temp_directory:
		temp_par = str(Path(temp_directory) / 'convertf.par')
		buildParFile(temp_par, input_stem, output_stem, geno_format, True)
		subprocess.run([str(executable), '-p', temp_par], check=True)

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Very basic wrapper of Nick's convertf utility. Not all options are supported.")

	parser.add_argument('--convertf_dir', help="directory containing convertf", default='/n/groups/reich/matt/pipeline/code/adaptive-pulldown')
	parser.add_argument('-i', '--input_stem', help="Input stem for geno,ind,snp files", required=True)
	parser.add_argument('-o', '--output_stem', help="Output stem for geno,ind,snp files", required=True)
	parser.add_argument('-f', '--geno_format', help="Format for output genotype file", choices=['eigenstrat', 'packedancestrymap', 'transpose_packed'], default='transpose_packed')

	args = parser.parse_args()

	convertf(args.convertf_dir, args.input_stem, args.output_stem, args.geno_format)
