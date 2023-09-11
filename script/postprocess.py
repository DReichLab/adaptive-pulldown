import argparse
from pathlib import Path
import re

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Post process adaptive pulldown WDL output to generate multimerge-friendly paths")

	parser.add_argument('files', nargs='*', help='WDL stdout with ID, path, logs, and (geno, ind, snp) files')

	args = parser.parse_args()

	for filename in args.files:
		with open(filename) as f:
			for line in f:
				fields = re.split('\t|\n', line)
				genetic_id = fields[0]
				pulldown_directory = Path(fields[1])
				print(pulldown_directory / genetic_id)
				print(pulldown_directory / (genetic_id + '_d') )
