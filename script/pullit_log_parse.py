import argparse
from pathlib import Path
import re

expected_snp_panel_headers = ['Panel', 'SNPs', 'Hits', 'Mean', 'Depth', 'TotalDepth']

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Parse pullit log to retrieve values to tab-delimited key-value text format")

	parser.add_argument('pullit_log', help='pullit log file output to parse')
	label_group = parser.add_mutually_exclusive_group()
	label_group.add_argument('-l', '--label', help='ID label to preface output')
	label_group.add_argument('-i', '--infer_label', action='store_true', help='Use beginning of filename without last two suffixes to infer label.')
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
	elif args.infer_label:
		path = Path(args.pullit_log)
		s = path.name
		# remove last two suffixes .pullit.log
		for suffix in path.suffixes[-2:][::-1]:
			s = s.removesuffix(suffix)
		output.append(s)
	for key, value in values.items():
		output.append(key)
		output.append(value)
	print('\t'.join(str(x) for x in output))
