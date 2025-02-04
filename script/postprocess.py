import argparse
from pathlib import Path
import re

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Post process adaptive pulldown WDL output to generate multimerge-friendly paths")

	parser.add_argument('files', nargs='*', help='WDL stdout with ID, path, logs, and (geno, ind, snp) files')
	parser.add_argument('--hist', action='store_true', help='histogram file from histmake that can be used to ')
	parser.add_argument('--damage_scored_bam', action='store_true', help='path to bam/cram with damage score')

	args = parser.parse_args()

	for filename in args.files:
		with open(filename) as f:
			for line in f:
				fields = re.split('\t|\n', line)
				genetic_id = fields[0]
				pulldown_directory = Path(fields[1])
				if not args.hist and not args.damage_scored_bam:
					print(pulldown_directory / genetic_id)
					print(pulldown_directory / (genetic_id + '_d') )
				
				histmake_log = pulldown_directory / fields[2]
				damagescore_log = pulldown_directory / fields[3]
				pullit_normal_log  = pulldown_directory / fields[4]
				pullit_damage_restricted_log = pulldown_directory / fields[5]
				pullit_normal_stem = pulldown_directory / fields[6]
				pullit_damage_restricted_stem = pulldown_directory / fields[7]
				histmake_histogram = fields[8]
				damage_scored_bam = fields[9]
				
				if args.hist:
					print(histmake_histogram)
				if args.damage_scored_bam:
					print(damage_scored_bam)
