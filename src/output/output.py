import yaml
import numpy as np
import pandas as pd

from pathlib import Path

from typing import Callable
from formats import Bounds, OptimizerSolution

from .tt import check as check_tt
from .skater import check as check_skater
from .utilities import RateData, ConvergeError, unpack_solution_set, export_pandas

def create_dataframe(data_sets:dict[str,list[OptimizerSolution]],check:Callable[[list[OptimizerSolution]],list[RateData]]) -> pd.DataFrame:

	# Allocate lists for pandas dataframe
	lines = {'chromosome':[],'strand':[],'gene':[],'type':[],'start':[],'stop':[],'value':[],'replicated':[],'converged':[],'lower':[],'upper':[],'valid_dependencies':[],'empirics':[],'event':[]}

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
			lines['empirics'].append(line.empirics)
	
	# Convert to categorical data
	return pd.DataFrame({c:pd.Categorical(lines[c]) if c in ['chromosome','strand','gene','type','event'] else lines[c] for c in lines.keys()})

def outputDataframe(config_path:Path,out_path:Path,bounds:Bounds|None=None):

	# Find optimizer solution files
	with open(config_path,'r') as file:
		config = yaml.safe_load(file)
	solution_path = Path(config['output']['directory']) / 'out'

	# Load solutions
	s = unpack_solution_set(solution_path)

	# Determine solution checker
	if bounds == None:
		chk = check_tt
	else:
		# Get timepoints
		times = np.array(config['experimental']['times'])
		def chk(solutions:list[OptimizerSolution]) -> list[RateData]:
			return check_skater(solutions,times,bounds)

	# Create dataframe from solutions
	dataframe = create_dataframe(s,chk)
	export_pandas(dataframe,out_path)
