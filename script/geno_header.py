import argparse
from pathlib import Path
import re

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Inspect a genotype header file. Optionally replace the individual or SNP file hashes in place.")

	parser.add_argument('geno', help='Genotype file to have its header inspected or overwritten. File should be in packed ancestry map or transpose packed format.')
	parser.add_argument('-i', '--individual_hash', help="hex string to replace Nick's 32 bit hash of the individuals from the ind file")
	parser.add_argument('-s', '--snp_hash', help="hex string to replace Nick's 32 bit hash of the snp file")
	parser.add_argument('-n', '--header_size', type=int, default=48, help="size of header to overwrite")

	args = parser.parse_args()

	mode = 'rb'
	if args.individual_hash or args.snp_hash:
		mode = 'rb+'
	with open(args.geno, mode) as f:
		original_header = f.read(args.header_size)

		truncated_header = original_header.decode('utf-8').strip('\x00')
		fields = truncated_header.split()
		file_format = fields[0]
		num_samples = int(fields[1])
		num_snps = int(fields[2])
		individual_hash = int(fields[3], 16)
		snp_hash = int(fields[4], 16)

		print(truncated_header)

		if(args.individual_hash or args.snp_hash):
			if (args.individual_hash):
				individual_hash = int(args.individual_hash, 16)
			if (args.snp_hash):
				snp_hash = int(args.snp_hash, 16)

			header_string = f'{file_format} {num_samples:7d} {num_snps:7d} {individual_hash:x} {snp_hash:x}'

			print(header_string)
			header = bytes(header_string, 'utf-8')
			bytes_to_pad = args.header_size - len(header)
			if bytes_to_pad < 0:
				raise ValueError(f'Required header size is too big {len(header)} for fixed size header {args.header_size}')
			else:
				f.seek(0)
				f.write(header)
				# pad with null
				if bytes_to_pad > 0:
					f.write(bytes('\x00' * bytes_to_pad, 'utf-8'))
