"""
File: transpose_test.py
Author: Greg Soos (grs495)
Last modified: 10.11.2023

A testing suite to ensure the transposepacked format converts properly as expected.
Geno/ind/snp triplets should exist in test directory.
Implicitly assumed that each test file within a triplet shares the same prefix (e.g. test1.geno, 
test1.snp, test1.ind), has the geno/ind/snp suffixes, and is stored in eigenstrat format.
Also assumed that every triplet shares the same snp set.
"""

import unittest
import tempfile
import os.path
import subprocess

def buildParFile(fileName, _input, _output, _format, hashCheck = 'YES'):
	"""Builds parameter file for convertf"""
	if hashCheck == 'YES':
		parFileText = f'''genotypename:    {_input}.geno 
		              snpname:         {_input}.snp
		              indivname:       {_input}.ind
		              outputformat:    {_format}
		              genotypeoutname: {_output}.geno
		              snpoutname:      {_output}.snp
		              indivoutname:    {_output}.ind'''
	elif hashCheck == 'NO':
		parFileText = f'''genotypename:    {_input}.geno 
		              snpname:         {_input}.snp
		              indivname:       {_input}.ind
		              outputformat:    {_format}
		              hashcheck:       {hashCheck}
		              genotypeoutname: {_output}.geno
		              snpoutname:      {_output}.snp
		              indivoutname:    {_output}.ind'''
	else:
		raise ValueError('hashCheck must be YES or NO.')

	with open(fileName, 'w') as f:
		f.write(parFileText)

def buildMergeFile(fileName, mergeType, mergeList, _output, _format):
	"""Builds parameter file for multimerge or mergeit"""
	if mergeType == 'multimerge':
		parFileText = f"""mergelistname:   {mergeList}
		              outstem:     {_output}
		              outputformat:  {_format}
		              singlesnpname:   YES""" # for purpose of test suite, use same snp set
	elif mergeType == 'mergeit':
		with open(mergeList, 'r') as f: # assume only two lines in mergeList for mergeit
			inputs = [line.rstrip() for line in f]
		parFileText = f"""ind1: {inputs[0]}.ind
		              snp1: {inputs[0]}.snp
		              geno1: {inputs[0]}.geno
		              ind2: {inputs[1]}.ind
		              snp2: {inputs[1]}.snp
		              geno2: {inputs[1]}.geno
		              indoutfilename: {_output}.ind 
		              snpoutfilename: {_output}.snp
		              genooutfilename: {_output}.geno
		              outputformat: {_format}
		              strandcheck: NO"""
	else:
		raise ValueError('mergeType must be multimerge or mergeit.')

	with open(fileName, 'w') as f:
		f.write(parFileText)

class TestTranspose(unittest.TestCase):
	"""Methods of form test1_* test conversions; methods of form test2_* test merges."""

	@classmethod
	def setUpClass(cls):
		"""Take input files and calculate hash values to compare against during tests."""
		
		# Find geno/ind/snp files to test
		cls.test_geno_filenames = []
		cls.test_ind_filenames = []
		cls.test_snp_filenames = []
		cls.hashOrig = []
		testFiles = os.listdir('test')
		for testFile in testFiles: # identify and categorize files
			if testFile.endswith('.geno'):
				cls.test_geno_filenames.append(testFile)
			elif testFile.endswith('.ind'):
				cls.test_ind_filenames.append(testFile)
			elif testFile.endswith('.snp'):
				cls.test_snp_filenames.append(testFile)
			else:
				pass
		cls.test_geno_filenames.sort() # files were not being loaded to list alphanumerically
		cls.test_ind_filenames.sort()
		cls.test_snp_filenames.sort()

		# Hash each input geno file (to compare against during conversion tests after running conversions)
		for inputGeno in cls.test_geno_filenames:
			cls.hashOrig.append(subprocess.run(['sha256sum', f'test/{inputGeno}'], stdout = subprocess.PIPE).stdout)	
		
		# Run merges on test files -- will hash results of each merge and compare against during tests
		with tempfile.TemporaryDirectory() as temp_directory:

			# "Manual" merge, i.e. concatenate input geno files side-by-side
			mergeResults = os.path.join(temp_directory, 'mergeResult')
			with open(mergeResults, 'w') as f:
				g = []
				for i in range(len(cls.test_geno_filenames)):
					g.append(open(f'test/{cls.test_geno_filenames[i]}', 'r'))
				for line in g[0]: # step through line-by-line writing from each input geno file to output
					f.write(line.rstrip())
					for i in range(1, len(g)):
						f.write(g[i].readline().strip())
					f.write('\n')
				for _file in g:
					_file.close()
			cls.hashOrigManualmerge = subprocess.run(['sha256sum', mergeResults], stdout = subprocess.PIPE).stdout # manual merge results

			# Multimerge
			parFile = os.path.join(temp_directory, 'multiMerge.par') # create file paths for merge par file and list of files to merge
			mergeList = os.path.join(temp_directory, 'mergelist')
			with open(mergeList, 'w') as f: # Write list of input geno files to merge
				for inputGeno in cls.test_geno_filenames:
					f.write(f'test/{inputGeno[:-5]}\n')
			buildMergeFile(parFile, 'multimerge', mergeList, mergeResults, 'eigenstrat') # build par file for merge
			subprocess.run(['./multimerge', '-p', parFile], stdout = subprocess.DEVNULL) # run merge
			cls.hashOrigMultimerge	= subprocess.run(['sha256sum', f'{mergeResults}.geno'], stdout = subprocess.PIPE).stdout # multimerge results
			
			# Mergeit	
			with open(f'{mergeResults}.geno', 'w') as f: # first pass has "results" as first geno/ind/snp files
				with open(f'test/{cls.test_geno_filenames[0]}', 'r') as g:
					f.write(g.read())
			with open(f'{mergeResults}.ind', 'w') as f:
				with open(f'test/{cls.test_ind_filenames[0]}', 'r') as g:
					f.write(g.read())
			with open(f'{mergeResults}.snp', 'w') as f:
				with open(f'test/{cls.test_snp_filenames[0]}', 'r') as g:
					f.write(g.read())
			parFile = os.path.join(temp_directory, 'mergeIt.par')
			# mergeit can only merge 2 geno files at a time so step through merging results from previous
			# mergeit and the next input geno file in the list
			for i in range(1, len(cls.test_geno_filenames)):
				with open(mergeList, 'w') as f:
					f.write(f'{mergeResults}\ntest/{cls.test_geno_filenames[i][:-5]}')
				buildMergeFile(parFile, 'mergeit', mergeList, mergeResults, 'eigenstrat') # build new mergeit par file each pass
				subprocess.run(['./mergeit', '-p', parFile], stdout = subprocess.DEVNULL) # run mergeit
			cls.hashOrigMergeit = subprocess.run(['sha256sum', f'{mergeResults}.geno'], stdout = subprocess.PIPE).stdout # mergeit results

	def test1_0(self): # control test
		"""EIG >>convertf>> PACK >>convertf>> EIG"""
		hashResults = []
		with tempfile.TemporaryDirectory() as temp_directory:
	
			# Define file paths (minus suffixes) -- these are constructed outside loop because they do
			# not change between passes. Those within loop need to change b/c they change input files	
			pack1 = os.path.join(temp_directory, 'pack1')
			eig2 = os.path.join(temp_directory, 'eig2')
			
			# Build par files for convertf runs (that are same for every pass)
			parFile2 = os.path.join(temp_directory, 'pack2eig1.par')
			buildParFile(parFile2, pack1, eig2, 'EIGENSTRAT')

			for i in range(len(TestTranspose.test_geno_filenames)):
				
				# Define remaining file paths and build par files for those that NEED to be done for each loop pass
				eig1 = f'test/{TestTranspose.test_geno_filenames[i][:-5]}'
				parFile1 = os.path.join(temp_directory, 'eig2pack1.par')
				buildParFile(parFile1, eig1, pack1, 'PACKEDANCESTRYMAP')

				# Run convertf
				subprocess.run(['./convertf', '-p', parFile1], stdout = subprocess.DEVNULL)
				subprocess.run(['./convertf', '-p', parFile2], stdout = subprocess.DEVNULL)
				
				# Compute hash results
				hashResults.append(subprocess.run(['sha256sum', f'{eig2}.geno'], stdout = subprocess.PIPE).stdout)

		# Compare hash results to input geno's hash
		for i in range(len(TestTranspose.test_geno_filenames)):
			self.assertEqual(TestTranspose.hashOrig[i].decode().split('  ')[0], hashResults[i].decode().split('  ')[0])

	def test1_1(self):
		"""EIG >>convertf>> PACK >>transpose>> TPACK >>transpose>> PACK >>convertf>> EIG"""
		hashResults = []
		with tempfile.TemporaryDirectory() as temp_directory:
			
			# Define file paths (minus suffixes)
			pack1 = os.path.join(temp_directory, 'pack1') # will overwrite these files for each pass 
			tpack1 = os.path.join(temp_directory, 'tpack1')
			pack2 = os.path.join(temp_directory, 'pack2')
			eig2 = os.path.join(temp_directory, 'eig2')

			# Build par files for convertf runs
			parFile2 = os.path.join(temp_directory, 'pack2eig1.par')
			buildParFile(parFile2, pack2, eig2, 'EIGENSTRAT')

			for i in range(len(TestTranspose.test_geno_filenames)):
				
				# Define remaining file paths and build par files for those that NEED to be done for each loop pass
				eig1 = f'test/{TestTranspose.test_geno_filenames[i][:-5]}'
				parFile1 = os.path.join(temp_directory, 'eig2pack1.par')
				buildParFile(parFile1, eig1, pack1, 'PACKEDANCESTRYMAP')
			
				# Run convertf/transpose
				subprocess.run(['./convertf', '-p', parFile1], stdout = subprocess.DEVNULL) # remove stdout arg if you want to see convertf's stdout
				subprocess.run(['./transpose', f'{pack1}.geno', f'{tpack1}.geno'], stdout = subprocess.DEVNULL)
				subprocess.run(['./transpose', f'{tpack1}.geno', f'{pack2}.geno'], stdout = subprocess.DEVNULL)
				for suffix in ['ind', 'snp']: # transpose does not create ind, snp files needed for final convertf
					subprocess.run(['cp', f'{pack1}.{suffix}', f'{pack2}.{suffix}'])
				subprocess.run(['./convertf', '-p', parFile2], stdout = subprocess.DEVNULL)
				
				# Compute hash of result and compare
				hashResults.append(subprocess.run(['sha256sum', f'{eig2}.geno'], stdout = subprocess.PIPE).stdout)
	
				# sanity check -- is geno file being written?
				#with open(f'{eig2}.geno', 'r') as f:
					#print(f.read())
	
		for i in range(len(TestTranspose.test_geno_filenames)):
			self.assertEqual(TestTranspose.hashOrig[i].decode().split('  ')[0], hashResults[i].decode().split('  ')[0]) # remove path from sha256sum result (decode from bytes to do so)

	def test1_2(self):
		"""EIG >>convertf>> PACK >>convertf>> TPACK >>transpose>> PACK >>convertf>> EIG"""
		hashResults = []
		with tempfile.TemporaryDirectory() as temp_directory:
                
			# Build file paths for input/output files	
			pack1 = os.path.join(temp_directory, 'pack1')
			tpack1 = os.path.join(temp_directory, 'tpack1')
			pack2 = os.path.join(temp_directory, 'pack2')
			eig2 = os.path.join(temp_directory, 'eig2')

			# Build file paths for par files and then build par files
			parFile2 = os.path.join(temp_directory, 'pack2tpack1.par')
			buildParFile(parFile2, pack1, tpack1, 'TRANSPOSE_PACKED')
			parFile3 = os.path.join(temp_directory, 'pack2eig1.par')
			buildParFile(parFile3, pack2, eig2, 'EIGENSTRAT')

			for i in range(len(TestTranspose.test_geno_filenames)):
				
				# Build remaining file paths and par files
				eig1 = f'test/{TestTranspose.test_geno_filenames[i][:-5]}'
				parFile1 = os.path.join(temp_directory, 'eig2pack1.par')
				buildParFile(parFile1, eig1, pack1, 'PACKEDANCESTRYMAP')

				# Run converts
				subprocess.run(['./convertf', '-p', parFile1], stdout = subprocess.DEVNULL)
				subprocess.run(['./convertf', '-p', parFile2], stdout = subprocess.DEVNULL)
				subprocess.run(['./transpose', f'{tpack1}.geno', f'{pack2}.geno'], stdout = subprocess.DEVNULL)
				for suffix in ['ind', 'snp']:
					subprocess.run(['cp', f'{tpack1}.{suffix}', f'{pack2}.{suffix}'])			
				subprocess.run(['./convertf', '-p', parFile3], stdout = subprocess.DEVNULL)

				# Compute hash for results
				hashResults.append(subprocess.run(['sha256sum', f'{eig2}.geno'], stdout = subprocess.PIPE).stdout)
		
		# Compare results
		for i in range(len(TestTranspose.test_geno_filenames)):
			self.assertEqual(TestTranspose.hashOrig[i].decode().split('  ')[0], hashResults[i].decode().split('  ')[0])

	def test1_3(self):
		"""EIG >>convertf>> TPACK >>transpose>> PACK >>convertf>> EIG"""
		hashResults = []
		with tempfile.TemporaryDirectory() as temp_directory:

			# Build input/output file paths
			tpack1 = os.path.join(temp_directory, 'tpack1')
			pack1 = os.path.join(temp_directory, 'pack1')
			eig2 = os.path.join(temp_directory, 'eig2')

			# Build par file for convertf
			parFile2 = os.path.join(temp_directory, 'pack2eig1.par')
			buildParFile(parFile2, pack1, eig2, 'EIGENSTRAT')

			for i in range(len(TestTranspose.test_geno_filenames)):
				
				# Build remaining file paths and par files
				eig1 = f'test/{TestTranspose.test_geno_filenames[i][:-5]}'
				parFile1 = os.path.join(temp_directory, 'eig2tpack1.par')
				buildParFile(parFile1, eig1, tpack1, 'TRANSPOSE_PACKED')

				# Run conversions and transposes
				subprocess.run(['./convertf', '-p', parFile1], stdout = subprocess.DEVNULL)
				subprocess.run(['./transpose', f'{tpack1}.geno', f'{pack1}.geno'], stdout = subprocess.DEVNULL)
				for suffix in ['ind', 'snp']:
					subprocess.run(['cp', f'{tpack1}.{suffix}', f'{pack1}.{suffix}'])			
				subprocess.run(['./convertf', '-p', parFile2], stdout = subprocess.DEVNULL)

				# Hash results
				hashResults.append(subprocess.run(['sha256sum', f'{eig2}.geno'], stdout = subprocess.PIPE).stdout)
		
		# Compare results to input hash
		for i in range(len(TestTranspose.test_geno_filenames)):
			self.assertEqual(TestTranspose.hashOrig[i].decode().split('  ')[0], hashResults[i].decode().split('  ')[0])

	def test2_1(self):
		"""EIG + EIG >>convertf>> TPACK + TPACK >>merge_transpose>> TPACK >>transpose>> PACK >>convertf>> EIG"""
		with tempfile.TemporaryDirectory() as temp_directory:

			# Build file paths for input/output files
			eig1 = []; tpack1 = []
			for i in range(len(TestTranspose.test_geno_filenames)):
				eig1.append(f'test/{TestTranspose.test_geno_filenames[i][:-5]}')
				tpack1.append(os.path.join(temp_directory, f'tpackInput{i + 1}'))
			tpack2 = os.path.join(temp_directory, 'tpack2')
			pack1 = os.path.join(temp_directory, 'pack1')
			eig2 = os.path.join(temp_directory, 'eig2')

			# Build par files for convertf runs and mergelist for merge_transpose
			parFiles1 = []
			for i in range(len(TestTranspose.test_geno_filenames)):
				parFiles1.append(os.path.join(temp_directory, f'eig2tpack1_{i + 1}.par'))
				buildParFile(parFiles1[i], eig1[i], tpack1[i], 'TRANSPOSE_PACKED')
			mergeList = os.path.join(temp_directory, 'mergelist')
			with open(mergeList, 'w') as f:
				for inputGeno in tpack1:
					f.write(f'{inputGeno}\n') # okay to end with newline for last line?
			parFile2 = os.path.join(temp_directory, 'pack2eig1.par')
			buildParFile(parFile2, pack1, eig2, 'EIGENSTRAT', hashCheck = 'NO')

			# Run conversions, merge, and transpose
			for i in range(len(TestTranspose.test_geno_filenames)):
				subprocess.run(['./convertf', '-p', parFiles1[i]], stdout = subprocess.DEVNULL)
			subprocess.run(['./merge_transpose', '-l', mergeList, '-o', f'{tpack2}.geno'], stdout = subprocess.DEVNULL)
			subprocess.run(['./transpose', f'{tpack2}.geno', f'{pack1}.geno'], stdout = subprocess.DEVNULL) 
			for ind_file in TestTranspose.test_ind_filenames: # create combined ind file
				with open(f'test/{ind_file}', 'r') as f:
					inds = f.read()
				with open(f'{pack1}.ind', 'a') as f:
					f.write(inds); f.write('\n')
			subprocess.run(['cp', f'test/{TestTranspose.test_snp_filenames[0]}', f'{pack1}.snp'], stdout = subprocess.DEVNULL) # cp snp file
			subprocess.run(['./convertf', '-p', parFile2], stdout = subprocess.DEVNULL)
		
			# Hash result	
			hashResult = subprocess.run(['sha256sum', f'{eig2}.geno'], stdout = subprocess.PIPE).stdout

		# Test transpose_merge result against other merge results; decode and split to get just hash code from sha256sum stdout		
		self.assertEqual(TestTranspose.hashOrigManualmerge.decode().split('  ')[0], hashResult.decode().split('  ')[0])
		self.assertEqual(TestTranspose.hashOrigMergeit.decode().split('  ')[0], hashResult.decode().split('  ')[0])
		self.assertEqual(TestTranspose.hashOrigMultimerge.decode().split('  ')[0], hashResult.decode().split('  ')[0])

	# Following methods to be added once convertf supports converting transpose_packed to other format
	# Also should add support for checking packedancestrymap hashes
	
	#def test1_1(self):
	#	"""EIG >>convertf>> PACK >>convertf>> TPACK >>convertf>> EIG"""

	#def test1_2(self):
	#	"""EIG >>convertf>> PACK >>transpose>> TPACK >>convertf>> EIG"""

	#def test1_3(self):
	#	"""EIG >>convertf>> PACK >>convertf>> TPACK >>convertf>> PACK >>convertf>> EIG"""

	#def test1_5(self):
	#	"""EIG >>convertf>> PACK >>transpose>> TPACK >>convertf>> PACK >>convertf>> EIG"""

	#def test1_7(self):
	#	"""EIG >>convertf>> TPACK >>convertf>> EIG"""

	#def test1_8(self):
	#	"""EIG >>convertf>> TPACK >>convertf>> PACK >>convertf>> EIG"""

if __name__ == '__main__':
	unittest.main()
