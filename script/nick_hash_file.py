import argparse
import pyximport; pyximport.install(language_level=3)
import nick_hash

def ind_hash(filename):
	identifiers = []
	with open(filename) as f:
		for line in f:
			identifier, sex, group = line.split()
			identifiers.append(identifier)
	return nick_hash.nick_hasharr(identifiers)

def snp_hash(filename):
	identifiers = []
	with open(filename) as f:
		for line in f:
			snp_name, chromosome, genetic_position, sequence_position, value1, value2 = line.split()
			identifiers.append(snp_name)
	return nick_hash.nick_hasharr(identifiers)

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Compute Nick's custom hash on a ind or snp file.")

	file_group = parser.add_mutually_exclusive_group(required=True)
	file_group.add_argument('-i', '--ind_file', help="Individual (ind) file to compute hash", nargs='+')
	file_group.add_argument('-s', '--snp_file', help="SNP file to compute hash", nargs='+')

	args = parser.parse_args()

	if args.ind_file:
		for f in args.ind_file:
			hash_value = ind_hash(f)
			print(f'{f}\t{hash_value}')
	elif args.snp_file:
		for f in args.snp_file:
			hash_value = snp_hash(f)
			print(f'{f}\t{hash_value}')
	else:
		raise ValueError('unknown hash type')
