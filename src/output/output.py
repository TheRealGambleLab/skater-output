import yaml
import numpy as np

from pathlib import Path

from formats import Bounds, OptimizerSolution

from .tt import check as check_tt
from .skater import check as check_skater
from .utilities import RateData, unpack_solution_set, create_dataframe, export_pandas

def outputDataframe(config_path:Path,out_path:Path,bounds:Bounds=None):

	# Find optimizer solution files
	with open(config_path,'r') as file:
		config = yaml.safe_load(file)
	solution_path = Path(config['output']['directory']) / 'out'

	# Load solutions
	solutions = unpack_solution_set(solution_path)

	# Determine solution checker
	if bounds == None:
		chk = check_tt
	else:
		# Get timepoints
		times = np.array(config['experimental']['times'])
		def chk(solutions:list[OptimizerSolution]) -> list[RateData]:
			check_skater(solutions,times,bounds)

	# Create dataframe from solutions
	dataframe = create_dataframe(solutions,chk)
	export_pandas(dataframe,out_path)
