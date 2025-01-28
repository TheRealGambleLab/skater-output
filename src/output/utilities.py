import pickle
import logging
import pandas as pd

from pathlib import Path
from copy import deepcopy
from typing import Callable
from dataclasses import dataclass
from collections import defaultdict

from formats import OptimizerSolution

class ConvergeError(Exception): pass

@dataclass
class RateData:
	chromosome:str
	strand:str
	gene:str
	type:str
	start:int
	stop:int
	value:float
	replicated:bool
	converged:bool
	lower:bool
	upper:bool
	valid_dependencies:bool
	event:str

def unpack_solution_set(directory:Path)->dict[str,list[OptimizerSolution]]:
	"""
	Reads all solutions in output directory and creates a single output dictionary. Prints update every 1000 files.

	Parameters:
	directory : path to directory
	
	Returns:
	solutions : solutions database {gene_name : [run solutions]}
	"""
	logger = logging.getLogger('__main__')
	# Reads a path and returns a dictionary of {gene_name : [solutions]}
	dir = Path(directory)
	solutions = defaultdict(list)
	counter = 0
	for filename in dir.iterdir():	
		try:
			with open(filename,'rb') as fb: x:OptimizerSolution = pickle.load(fb)
			solutions[x.gene].append(x)
		except (FileNotFoundError, IsADirectoryError, PermissionError, TimeoutError, EOFError, pickle.UnpicklingError, ImportError, TypeError, AttributeError) as e: logger.debug(f'{filename}\t{e}')		
		counter += 1
		if counter % 1000 == 0:
			logger.info(f'read {counter}')
	return solutions

def overlap(introns:list[tuple[int,int]],cps:list[int]) -> list[set[int]]:
	"""overlap sorts a list of introns into windows containing overlapping introns.

	"""
	localInt = deepcopy(introns)
	localInt.sort(key = lambda x: (x[0],-1*x[1]))
	segments = dict()
	while len(localInt) > 0:
		check = True
		bound = [localInt[0][0],localInt[0][1]]
		temp = [localInt.pop(0)]
		while check:
			check = False
			for i in localInt[:]:
				if bound[0] <= i[0] <= bound[1]:
					if i[1] > bound[1]:
						bound[1] = i[1]
					temp.append(i)
					localInt.remove(i)
					check = True
				elif bound[0] <= i[1] <= bound[1]:
					if i[0] < bound[0]:
						bound[0] = i[0]
					temp.append(i)
					localInt.remove(i)
					check = True
			temp.sort(key=lambda x: (x[1],x[0]))
		segments[(bound[0],bound[1])] = temp
	out = []
	cps_out = set([i+len(introns) for i in range(len(cps))])
	for j,k in segments.items():
		if any([j[0] < c < j[1] for c in cps]):
			for i in k:
				cps_out.add(introns.index(i))
		else: out.append({introns.index(i) for i in k})
	out.append(cps_out)
	return out

def event_str(introns:list[tuple[int,int]],cps:list[int],n:tuple[int,int,int],neg_strand:bool=False) -> str:
	local_introns = [(i[0],i[1]) for i in introns]
	local_introns.sort(key=lambda x: (x[1],x[0]))
	local_cps = [i for i in cps]
	local_cps.sort()
	
	try: i_idx = local_introns.index((n[0],n[1]))
	except ValueError: i_idx = -1

	if neg_strand:
		five = list(set([i[1] for i in local_introns]))
		three = list(set([i[0] for i in local_introns]))
	else:
		five = list(set([i[0] for i in local_introns]))
		three = list(set([i[1] for i in local_introns]))
	cleave = list(set(i for i in local_cps))
	five.sort(reverse=neg_strand)
	three.sort(reverse=neg_strand)
	cleave.sort(reverse=neg_strand)

	critPoint = []
	for i,j in enumerate(five):
		if neg_strand:
			if j == n[1]: critPoint.append( (j,'F',i) )
			else: critPoint.append( (j,'f',i) )
		else:
			if j == n[0]: critPoint.append( (j,'F',i) )
			else: critPoint.append( (j,'f',i) )
	for i,j in enumerate(three):
		if neg_strand:
			if j == n[0]: critPoint.append( (j,'T',i) )
			else: critPoint.append( (j,'t',i) )
		else:
			if j == n[1]: critPoint.append( (j,'T',i) )
			else: critPoint.append( (j,'t',i) )
	for i,j in enumerate(cleave):
		if j == n[2]: critPoint.append( (j,'C',i))
		else: critPoint.append( (j,'c',i)) 
	critPoint.sort(reverse=neg_strand) # [(normalized position, type ('F,T,C'), number)]

	# Write event code
	code = ''
	for i in critPoint: code += i[1] + str(i[2])
	
	# Add junctions to eventCode
	junction = []
	for j,i in enumerate(local_introns):
		if neg_strand: i = (i[1],i[0])
		temp = [-1,-1,j]
		for j in critPoint: #critPoint is still sorted list
			if i[0] == j[0] and (j[1] == 'f' or j[1] == 'F'): # critpoint is intron start
				temp[0] = j[2]
			elif i[1] == j[0] and (j[1] == 't' or j[1] == 'T'): # critpoint is intron end
				temp[1] = j[2]
		if temp[0] < 0 or temp[1] < 0: raise TypeError('Invalid Intron')
		junction.append(temp)
	junction.sort(key=lambda x: (x[1],x[0]))
	for j in junction:
		if j[2] == i_idx: code += 'J'+str(j[0])+'_'+str(j[1])
		else: code += 'j'+str(j[0])+'_'+str(j[1])
	return code

def define_events(intron_list:list[tuple[int,int]],cps_list:list[int],temp:list[set[int]],neg_strand:bool=False) -> list[str]:
	basic_introns = [intron_list[i] for i in temp[-1] if i<len(intron_list)]
	out = ['' for _ in range(len(intron_list)+len(cps_list))]
	for x in temp:
		local_introns = list(set([intron_list[i] for i in x if i < len(intron_list)]+basic_introns))
		for i in x: 
			if i < len(intron_list):
				out[i] = event_str(local_introns,cps_list,(intron_list[i][0],intron_list[i][1],-1),neg_strand)
			else:
				out[i] = event_str(local_introns,cps_list,(0,0,cps_list[i-len(intron_list)]),neg_strand)
	return out

def create_dataframe(data_sets:dict[str,list[OptimizerSolution]],check:Callable[[list[OptimizerSolution]],list[RateData]]) -> pd.DataFrame:

	# Allocate lists for pandas dataframe
	lines = {'chromosome':[],'strand':[],'gene':[],'type':[],'start':[],'stop':[],'value':[],'replicated':[],'converged':[],'lower':[],'upper':[],'valid_dependencies':[],'event':[]}

	for q in data_sets.values():
		if len(q) < 2: continue
		try: data_list = check(q)
		except ConvergeError: continue

		for line in data_list:
			lines['chromosome'].append(line.chromosome)
			lines['strand'].append(line.strand)
			lines['gene'].append(line.gene)
			lines['type'].append(line.type)
			lines['start'].append(line.start)
			lines['stop'].append(line.stop)
			lines['value'].append(line.value)
			lines['replicated'].append(line.replicated)
			lines['converged'].append(line.converged)
			lines['lower'].append(line.lower)
			lines['upper'].append(line.upper)
			lines['valid_dependencies'].append(line.valid_dependencies)
			lines['event'].append(line.event)
	
	# Convert to categorical data
	for c in ['chromosome','strand','gene','type','event']: lines[c] = pd.Categorical(lines[c])

	return pd.DataFrame(lines)

def export_pandas(dataframe:pd.DataFrame,out_path:Path) -> None:
	if out_path.suffix == '.parquet': dataframe.to_parquet(out_path,index=False)
	elif out_path.suffix == '.obj' or out_path.suffix == '.pkl': dataframe.to_pickle(out_path)
	elif out_path.suffix == '.csv': dataframe.to_csv(out_path,index=False)
	else: dataframe.to_csv(out_path,index=False,sep='\t')