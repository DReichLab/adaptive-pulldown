import argparse
from pathlib import Path
import re

expected_snp_panel_headers = ['Panel', 'SNPs', 'Hits', 'Mean', 'Depth', 'TotalDepth']

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Parse pullit log to retrieve values to tab-delimited key-value text format")

	parser.add_argument('pullit_log', help='pullit log file output to parse')
	parser.add_argument('-l', '--label', help='ID label to preface output')
	args = parser.parse_args()

	values = {}
	with open(args.pullit_log) as f:
		for line in f:
			if 'coverage report (autosomes):' in line:
				break
		header = f.readline()
		header_elements = header.split()
		for h1, h2 in zip(header_elements, expected_snp_panel_headers):
			if h1 != h2:
				raise ValueError('header mismatch')
		line = f.readline()
		while line.strip().startswith('coverage:'):
			fields = line.split()
			panel = fields[1]
			panel_autosomes = int(fields[2])
			distinct_snps = int(fields[3])
			coverage_depth = float(fields[4])
			total_hits = int(fields[5])
			
			values[f'distinct_snps_{panel}'] = distinct_snps
			values[f'total_hits_{panel}'] = total_hits
			line = f.readline()
			
		for line in f:
			if line.startswith('dupcount'):
				values['dupcount'] = int (line.split()[-1])
			if line.startswith('valid genotypes'):
				fields = line.split()
				values['all_snps'] = int (fields[2])
				values['invalid_snps'] = int(fields[4])
				values['mean_error_probability'] = float(fields[-1])
			
	output = []
	if args.label:
		output.append(args.label)
	for key, value in values.items():
		output.append(key)
		output.append(value)
	print('\t'.join(str(x) for x in output))
