import argparse
import subprocess
import sys

def is_read_group_line(line):
	return line.startswith('@RG')

def samtools_read_group_header(bam_file):
	result = subprocess.run(['samtools', 'view', '-H', bam_file], stdout=subprocess.PIPE, check=True, universal_newlines=True)
	read_group_lines = filter(is_read_group_line, result.stdout.split('\n'))
	return read_group_lines

# we are only interested in the read group id and library parts of the read group header
def parse_id_and_library(read_group_line):
	read_group_id = None
	library = None

	fields = read_group_line.split()
	for field in fields:
		if field.startswith('ID:'):
			if read_group_id:
				raise ValueError(f'multiple read group id fields {read_group_id}, {field}')
			read_group_id = field[3:]
		elif field.startswith('LB:'):
			if library:
				raise ValueError(f'multiple library id fields {library}, {field}')
			library = field[3:]
	return read_group_id, library


def samtools_read_group_ids_and_libraries(bam_file):
	return [parse_id_and_library(line) for line in samtools_read_group_header(bam_file)]

def read_group_categories(bam, output_filename):
	count = 0
	with open(output_filename, 'w') as f:
		for read_group_id, library in samtools_read_group_ids_and_libraries(bam):
			print(f'{read_group_id} {count}', file=f)
			count += 1
	return count

def read_group_categories_by_library(bam, output_filename):
	libraries = {}
	with open(output_filename, 'w') as f:
		for read_group_id, library in samtools_read_group_ids_and_libraries(bam):
			if library not in libraries:
				libraries[library] = len(libraries)
			print(f'{read_group_id} {libraries[library]}', file=f)
	return len(libraries)

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="""Divide the readgroups for a bam into separate categories for treatment by histmake.
	This requires samtools.
""")

	parser.add_argument('-b', '--bam', required=True, type=str)
	#parser.add_argument('-s', '--separate', action='store_true', help='Treat each read group as a separate category')
	parser.add_argument('-o', '--output_file', help='Write output to this file', required=True)

	args = parser.parse_args()

	read_group_categories(args.bam, args.output_file)
