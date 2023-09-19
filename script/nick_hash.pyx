import cython

# Cython implementation of Nick's custom hash functions
# These are used for packed geno headers

# in application ordering matters so we hash order dependent
def nick_hasharr(strings):
	cdef int hash_value, thash;

	hash_value = 0

	for s in strings:
		thash = nick_hashit(s)
		hash_value *= 17
		hash_value ^= thash
	return f'{hash_value:x}'

# simple and unimpressive hash function NJP
def nick_hashit (s):
	cdef int hash_value = 0

	for char in s:
		hash_value *= 23
		hash_value += int(char)
	hash_value *= 23 # C strings are null terminated, so python needs to replicate
	return f'{hash_value:x}'
