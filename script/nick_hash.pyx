import cython

# Cython implementation of Nick's custom hash functions (hasharr, hashit in admutils)
# These are used for packed geno headers

# in application ordering matters so we hash order dependent
def nick_hasharr(strings):
	cdef int hash_value, thash;

	hash_value = 0

	for s in strings:
		thash = nick_hashit(s)
		hash_value *= 17
		hash_value ^= thash
	return f'{(hash_value & 0xffffffff):x}' # Nick outputs the unsigned cast of the signed hash value

# simple and unimpressive hash function NJP
def nick_hashit (s):
	cdef int hash_value = 0

	for char in s:
		hash_value *= 23
		hash_value += ord(char) # ascii int value
	return hash_value
