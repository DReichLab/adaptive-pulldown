import argparse
import re
import sys
import os

sys.path.insert(0, '/n/groups/reich/matt/pipeline/code/adna-workflow/')
from read_groups_from_bam import read_groups_from_bam

# global defs
PARS_DIR = '~adm515/dev/adaptive_pulldown/pullsource/script'
PRGMS_DIR = '~adm515/dev/adaptive_pulldown/pullsource'
PRGMS_EXE = {
	'HISTMAKE' : 'histmake',
	'DAMAGESCORE' : 'damagescore',
	'PULLIT' : 'pullit',
	'MERGE' : 'multimerge'
	}
DEFAULT_PARS = 'base_pars'
PRGMS_ADDTL_PARS = {
	'HISTMAKE' : 'histmake_pars',
	'DAMAGESCORE' : 'damagescore_pars',
	'PULLIT' : 'pullit_pars',
	'MERGE' : 'merge_pars'
}
UDG_MAP = { 'half' : 'HALF',
			'minus' : 'MINUS',
			'plus' : 'PLUS',
			'partial' : 'HALF',
			'user' : 'HALF',
			'unk' : 'UNKNOWN' }
UDG_MAP_PATTERN = re.compile('|'.join(UDG_MAP), re.IGNORECASE)

# cli-based par override logic

# 	for each par to be set, base syntax is PAR=VALUE. This sets for all programs
# 	to set a par for specific programs, syntax is [PROGRAM_NAME,PROGRAM_NAME]PAR=VALUE
# 	to set a par for all programs EXCEPT those listed, syntax is ![PROGRAM_NAME,PROGRAM_NAME]PAR=VALUE
# 	any pars set at the cli will override those in the base par file templates
def parse_par(s):
	items = s.split('=')
	key = items[0].strip()
	if len(items) > 1:
		value = '='.join(items[1:])
	if ']' not in key:
		return [('ALL' , key, value)]
	a, b = key.split(']')
	key = b
	a = a.split('[')
	if a[0] != '' and a[0] != '!':
		raise KeyError("Only '!' is allowed to preceed [PRGMS].")
	return [("".join(a[0], prgm.upper()), key, value) for prgm in a[1].split(',')]

def parse_pars(items):
	d = {}
	if items:
		for item in items:
			for par in parse_par(item):
				if par[0] in d:
					d[par[0]].append((par[1], par[2]))
				else:
					d[par[0]] = [(par[1], par[2])]
	return d

# build pars dict for a given program, taking into account first the base par template, then the program-specific par template, and then the cli based pars
def build_pars(prgm, base_template_path, prgm_template_path, user_defined_pars):
	with open(base_template_path, 'r') as base_template:
		base_template_dict = {line.split(':')[0].strip() : line.split(':')[1].strip() for line in base_template.readlines()}
	with open(prgm_template_path, 'r') as prgm_template:
		prgm_template_dict = {line.split(':')[0].strip() : line.split(':')[1].strip() for line in prgm_template.readlines()}
	template_dict = dict(base_template_dict, **prgm_template_dict)
	if 'ALL' in user_defined_pars:
		for k, v in user_defined_pars['ALL']:
			template_dict[k] = v
	if prgm.upper() in user_defined_pars:
		for k, v in user_defined_pars[prgm.upper()]:
			template_dict[k] = v
	return template_dict

# UDG-based readgroup binning
def extract_udg_from_txt(lst):
	if len(lst) == 0:
		outUDG = ['UNKNOWN']
	else:
		outUDG = []
		for val in lst:
			try:
				outUDG.append(UDG_MAP[re.findall(UDG_MAP_PATTERN, val)[0]])
			except IndexError:
				outUDG.append('UNKNOWN')
	return outUDG

def run_histmake(pars, exe, cpg):
	pass

def run_damagescore(pars):
	pass

def run_pullit(pars):
	pass

def run_merge(pars):
	pass

if __name__ == "__main__":
	parser = argparse.ArgumentParser(help="run adaptive pulldown for a defined sample")

	parser.add_argument('-i', '--ind', required=True, help="ind name", type=str)
	parser.add_argument('-s', '--sex', default='U', choices=['M', 'F', 'U'], type=str)
	parser.add_argument('-g', '--group_id', type=str)
	parser.add_argument('-b', '--bam', required=True, type=str)
	parser.add_argument('-d', '--damage_bam_dir', default='', type=str, help="path to save damagescore-marked bams to. If not set, bams are not retained.")
	parser.add_argument('--udg', nargs='+', help="explicit per-RG UDG treatment string -- space delimited and must match number and order of RGs", default=[])
	parser.add_argument('--exe', help=f"path to directory containing {', '.join(PRGMS_EXE.keys())} executables", default=PRGMS_DIR)
	parser.add_argument('--base_pars', help=f"path to directory containing {DEFAULT_PARS} and {', '.join(PRGMS_ADDTL_PARS.keys())} par files", default=PARS_DIR)
	parser.add_argument("pars", metavar="![PRGM,PRGM]PARAM=VALUE", nargs='*')

	parser.parse_args()

	if not os.path.isfile(parser.bam):
		raise FileNotFoundError(f"source bam, {parser.bam}, not found!")
	
	# get RGs
	rg_lst = read_groups_from_bam(parser.bam)
	# determine RG UDG treatments
	rgParsedUDG = extract_udg_from_txt(rg_lst)
	if len(parser.udg) > 0:
		explicitUDG = extract_udg_from_txt(parser.udg)
	if len(explicitUDG) != len(rgParsedUDG):
		udg_tx_lst = rgParsedUDG
	else:
		udg_tx_lst = []
		for i in range(len(explicitUDG)):
			if rgParsedUDG[i] == 'UNKNOWN':
				udg_tx_lst.append(explicitUDG[i])
			else:
				udg_tx_lst.append(rgParsedUDG[i])
	# bin out rgs by udg tx
	rgs_by_udg = { udg : [] for udg in set(udg_tx_lst) }
	for i, rg in enumerate(rg_lst):
		rgs_by_udg[udg_tx_lst[i]].append(rg)
	# use these binned rgs to generate badrg list file
	for udg in rgs_by_udg:
		pulldownID = f"{parser.ind}___{udg}"
		with open(f"{pulldownID}.badRGs", 'w') as bad_RG_file:
			bad_RG_file.writelines([f"{s}\n" for s in set(rg_lst).difference(set(rgs_by_udg[udg]))])