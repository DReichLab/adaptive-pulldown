import argparse
import re
import subprocess
import sys
from pathlib import Path

DEAMINATION_STACK_REGEX = re.compile(r'## deamination probabilities for file \S+ histogram (?P<stack_number>\d+)\s+')
DEAMINATION_REGEX = re.compile(r'^\s*(?P<strand>\d)\s+(?P<position>-?\d+)\s+(?P<naive_c_t>[\.\d]+)\s+(?P<naive_g_a>[\.\d]+)\s+(?P<adjusted_c_t>[\.\d]+)\s+(?P<adjusted_g_a>[\.\d]+)')

READ_GROUPS_REGEX = re.compile(r'##rggroup:\s+(?P<read_group_id>\S+)\s+(?P<stack_number>\d+):\s+(?P<read_count>\d+)')
UDG_REGEX = re.compile(r'##\s+histogram\s+(?P<stack_number>\d+)\s+:\s+(?P<library_type>\w+):(?P<udg>\w+)')

class StackProperties():
	def __init__(self, stack_number):
		self.stack_number = int(stack_number)
		self.read_groups = []
		self.read_groups_read_count = []
		self.library_type = None
		self.udg = None
	
	def add_read_group(self, read_group, read_count):
		self.read_groups.append(read_group)
		self.read_groups_read_count.append(int(read_count))
		
	def reads(self):
		if len(self.read_groups_read_count) > 0:
			return sum(self.read_groups_read_count)
		return 1
		
# if all the stacks agree, report the single library_type, otherwise 'mixed'
def single_library_type(read_group_stacks):
	first = list(read_group_stacks.values())[0]
	for stack in read_group_stacks.values():
		if first.library_type != stack.library_type:
			return 'mixed'
	return first.library_type

# if all the stacks agree, report the single UDG treatment, otherwise 'mixed'
def single_udg_type(read_group_stacks):
	first = list(read_group_stacks.values())[0]
	for stack in read_group_stacks.values():
		if first.udg != stack.udg:
			return 'mixed'
	return first.udg

def histmake_stacks(histogram_file):
	summary = {}
	with open(histogram_file) as f:
		for match in re.finditer(READ_GROUPS_REGEX, f.read()):
			stack_number = match.group('stack_number')
			if stack_number not in summary:
				summary[stack_number] = StackProperties(stack_number)
			histogram = summary[stack_number]
			histogram.add_read_group(match.group('read_group_id'), match.group('read_count'))
		f.seek(0)
		for match in re.finditer(UDG_REGEX, f.read()):
			stack_number = match.group('stack_number')
			if stack_number not in summary:
				summary[stack_number] = StackProperties(stack_number)
			histogram = summary[stack_number]
			histogram.library_type = match.group("library_type")
			histogram.udg = match.group("udg")
	return summary

damage_types = ['5ct1', '5ct2', '3ga1', '3ga2', '3ct1', '3ct2']
# return a dictionary of damage. For each damage type, value is average across stacks
def parse_mkdeamin(s, summary):
	damage_values = {d: [] for d in damage_types}
	
	lines = s.splitlines()
	index = 0
	weights = []
	while(index < len(lines) ):
		line = lines[index]
		match = re.match(DEAMINATION_STACK_REGEX, line)
		if match:
			stack_number = match.group('stack_number')
			weights.append(summary[stack_number].reads())
		match = re.match(DEAMINATION_REGEX, line)
		if match:
			strand = int(match.group('strand'))
			position = int(match.group('position'))
			if strand == 0:
				if position == 1:
					damage_values['5ct1'].append(float(match.group('naive_c_t')))
				elif position == 2:
					damage_values['5ct2'].append(float(match.group('naive_c_t')))
				elif position == -1:
					damage_values['3ga1'].append(float(match.group('naive_g_a')))
					damage_values['3ct1'].append(float(match.group('naive_c_t')))
				elif position == -2:
					damage_values['3ga2'].append(float(match.group('naive_g_a')))
					damage_values['3ct2'].append(float(match.group('naive_c_t')))
		index += 1
	
	if sum(weights) == 0:
		raise ValueError('all stacks have zero reads, cannot compute damage average')

	length = len(damage_values['5ct1'])
	averages = {}
	for d in damage_types:
		if len(damage_values[d]) != length:
			raise ValueError('length mismatch')
		damage_sum = 0
		for weight, value in zip(weights, damage_values[d]):
			damage_sum += weight * value
		averages[d] = damage_sum / sum(weights)
	return averages

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description="Suite of postprocessing for Nick's histmake output.")

	parser.add_argument('--dir', help="directory containing mkdeamin", default=Path(__file__).resolve().parent.parent) # executable is up one level
	parser.add_argument('hist', nargs='+', help='histmake output from which to compute damage')
	parser.add_argument('--digits', type=int, default=3, help='Number of decimal digits to report in damage fraction')
	parser.add_argument('-d', '--damage', action='store_true', help="Wrapper of Nick's mkdeamin utility to estimate damage 5' C->T, 3' G->A, 3' C->T at end positions. This averages across read groups weighted by reads and ignores reverse strands")
	parser.add_argument('--damage_label_addition', help="Label to add to damage labels, for example, to differentiate between nuclear and MT")
	parser.add_argument('-l', '--library_type', action='store_true', help="Show library type and UDG treatment estimated for entire file")
	parser.add_argument('--udg', action='store_true', help="Show UDG treatment on its own line")
	parser.add_argument('-r', '--read_group', action='store_true', help='analyze read groups for library type (single v. double stranded) and UDG treatment')

	args = parser.parse_args()

	mkdeamin_exe = Path(args.dir) / 'mkdeamin'
	for histogram in args.hist:
		summaries = histmake_stacks(histogram)
		label = Path(histogram).stem

		if args.damage:
			damage_averages = None
			try:
				mkdeamin = subprocess.run([mkdeamin_exe, '-h', histogram], stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, check=True)
				damage_averages = parse_mkdeamin(mkdeamin.stdout, summaries)
			except subprocess.CalledProcessError as e:
				print(f'Warning: {histogram} - mkdeamin failed, likely an empty histogram (no reads): {e.stderr.strip()}', file=sys.stderr)
			except ValueError as e:
				print(f'Warning: {histogram} - cannot compute damage: {e}', file=sys.stderr)

			damage_out = [label]
			if damage_averages is not None:
				for damage_type, value in damage_averages.items():
					damage_label_parts = ['damage', damage_type]
					if args.damage_label_addition:
						damage_label_parts.insert(1, args.damage_label_addition)
					damage_out.append('_'.join(damage_label_parts))
					damage_out.append(f'{round(value, args.digits)}')
			else: # no damage computed, return -1
				for d in damage_types:
					damage_out += [d, '-1'] 
			print('\t'.join(damage_out))
		
		type_out = [label]
		if len(summaries) > 0:
			type_out.append('library_type')
			type_out.append(single_library_type(summaries))
			type_out.append('udg')
			type_out.append(single_udg_type(summaries))
			if args.library_type:
				print('\t'.join(type_out))
			if args.udg:
				print(single_udg_type(summaries))
			
			if args.read_group:
				for stack, summary in summaries.items():
					if len(summary.read_groups) > 0:
						for read_group in summary.read_groups:
							print('\t'.join([read_group, summary.library_type, summary.udg])) 
					else:
						print('\t'.join(['all', summary.library_type, summary.udg]))
		else:
			print(f'Warning: {histogram} - no stacks', file=sys.stderr)
