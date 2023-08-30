import argparse
import subprocess
import sys

def parse_histmake_histogram(filename):
	read_groups = {}
	types = {}
	with open(filename) as f:
		for line in f:
			if line.startswith("##"):
				if 'rggroup' in line:
					fields = line.split()
					read_group = fields[1]
					index = int(fields[2].strip(':'))
					read_groups[index] = read_group
				elif 'histogram' in line:
					fields = line.split()
					index = int(fields[2])
					types[index] = fields[4]
	if len(read_groups) != len(types):
		raise ValueError('mismatched read groups with histograms')

	for index in range(len(read_groups)):
		print(read_groups[index], types[index])


if __name__ == "__main__":
	parser = argparse.ArgumentParser(description='Find type (single v. double stranded, UDG treatment) inferred for library by histmake')

	parser.add_argument('histogram', help='file containing histogram output of histmake')

	args = parser.parse_args()

	parse_histmake_histogram(args.histogram)
