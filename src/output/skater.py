import numpy as np
import pandas as pd

from formats import Bounds, OptimizerSolution
from optimizeSkater.core import getTau
from optimizeSkater.evolve import getBounds

from .utilities import ConvergeError, RateData, overlap, define_events

def check(solutions:list[OptimizerSolution],timepoints:np.ndarray,bounds:Bounds) -> list[RateData]:
	"""
	Checks gene passes filtering criteria
	
	Parameters:
	solutions : list of solutions for a given gene
	timepoints : bounds for gene
	bounds : bounds for parameters
	"""
	# Sort arguments based on RSS
	solutions.sort(key=lambda x: x.scores)
	s0 = solutions[0]
	s1 = solutions[1]
	
	# Determine if solutions have converged
	if (s1.scores - s0.scores) > 0.001*s0.scores: raise ConvergeError()

	# Calculate bounds
	local_bound = getBounds(bounds,len(s0.introns),len(s0.tes),len(timepoints))
	initiation_rates = []

	# Get fixed values
	chrom = s0.chrom
	strand = s0.strand
	gene = s0.gene
	if strand == '+': 
		gene_start = s0.tss
		gene_end = max(s0.tes)
	else: 
		gene_start = min(s0.tes)
		gene_end = s0.tss

	# Iterate through parameters:

	# Initiation parameters
	initiation_rates = [RateData(chrom,strand,gene,n,gene_start,gene_end,s0.parameters[i],abs(s0.parameters[i] - s1.parameters[i]) / s0.parameters[i] < 0.01,s0.status[i] == 'T',s0.parameters[i] < local_bound[i][0],s0.parameters[i] > local_bound[i][1],False,'') for i,n in enumerate(['Gs','Gb','spawn','drb'])]
	# Check Gs, Gb, spawn, drb dependencies:
	# Gs: Gb & spawn
	initiation_rates[0].valid_dependencies = (initiation_rates[1].replicated and initiation_rates[1].converged and (not initiation_rates[1].lower) and (not initiation_rates[1].upper)) and (initiation_rates[2].replicated and initiation_rates[2].converged and (not initiation_rates[2].lower) and (not initiation_rates[2].upper))

	# Gb: spawn` & drb
	initiation_rates[1].valid_dependencies = (initiation_rates[2].replicated and initiation_rates[2].converged and (not initiation_rates[2].upper)) and (initiation_rates[3].replicated and initiation_rates[3].converged and (not initiation_rates[3].lower) and (not initiation_rates[3].upper))

	# spawn: Gs & Gb
	initiation_rates[2].valid_dependencies = (initiation_rates[0].replicated and initiation_rates[0].converged and (not initiation_rates[0].lower) and (not initiation_rates[0].upper)) and(initiation_rates[1].replicated and initiation_rates[1].converged and (not initiation_rates[1].lower) and (not initiation_rates[1].upper))

	# drb: spawn & drb
	initiation_rates[3].valid_dependencies = (initiation_rates[1].replicated and initiation_rates[1].converged and (not initiation_rates[1].lower) and (not initiation_rates[1].upper)) and (initiation_rates[2].replicated and initiation_rates[2].converged and (not initiation_rates[2].upper))

	# Introns / CPS
	splice_rates = [RateData(chrom,strand,gene,'splice',s0.introns[i][0],s0.introns[i][1],s0.parameters[j],abs(s0.parameters[j] - s1.parameters[j]) / s0.parameters[j] < 0.01,s0.status[j] == 'T',s0.parameters[j] < local_bound[j][0],s0.parameters[j] > local_bound[j][1],False,'') for i,j in enumerate(np.arange(4,4+len(s0.introns)))]
	if strand == '+':
		splice_rates.extend([RateData(chrom,strand,gene,'cleave',s0.tes[i],s0.tes[i]+1,s0.parameters[j],abs(s0.parameters[j] - s1.parameters[j]) / s0.parameters[j] < 0.01,s0.status[j] == 'T',s0.parameters[j] < local_bound[j][0],s0.parameters[j] > local_bound[j][1],False,'') for i,j in enumerate(np.arange(4+len(s0.introns),4+len(s0.introns)+len(s0.tes)))])
	else:
		splice_rates.extend([RateData(chrom,strand,gene,'cleave',s0.tes[i]-1,s0.tes[i],s0.parameters[j],abs(s0.parameters[j] - s1.parameters[j]) / s0.parameters[j] < 0.01,s0.status[j] == 'T',s0.parameters[j] < local_bound[j][0],s0.parameters[j] > local_bound[j][1],False,'') for i,j in enumerate(np.arange(4+len(s0.introns),4+len(s0.introns)+len(s0.tes)))])
	
	# Find intron dependencies
	temp = overlap(s0.introns,s0.tes)
	for x in temp:
		# Calculate event code
		chk = any([splice_rates[i].replicated and splice_rates[i].converged and not splice_rates[i].upper for i in x])
		for i in x: splice_rates[i].valid_dependencies = chk

	events = define_events(s0.introns,s0.tes,temp,s0.strand == '-')
	for i,e in enumerate(events): splice_rates[i].event = e

	# Elongation
	elongation_rates:list[RateData] = []
	if strand == '+':
		win_start = s0.tss
		end = gene_end + s0.downstream
		chk = True
		any_lower = False
		any_upper = False
		for i in range(len(timepoints)-2):
			idx = i-len(timepoints)-1
			win_end = win_start + s0.parameters[idx]*(timepoints[i+1] - timepoints[i])
			replicated = abs(s0.parameters[idx]-s1.parameters[idx])/s0.parameters[idx]<0.01
			converged = s0.status[idx]=='T'
			lower = s0.parameters[idx]<local_bound[idx][0]
			upper = s0.parameters[idx]>local_bound[idx][1]
			if win_start < gene_end: # Current window starts before final CPS
				any_lower = any_lower or lower
				any_upper - any_upper or upper
			chk = chk and replicated and converged and (not upper)
			
			done = True
			if win_end > end: win_end = end
			elif i == 7: win_end = end
			else: done = False

			if int(win_start) != int(win_end):
				elongation_rates.append(RateData(chrom,strand,gene,'elongation',int(win_start),int(win_end),s0.parameters[idx],replicated,converged,lower,upper,chk,''))

			if done: break
			else: win_start = win_end
	else:
		win_end = s0.tss
		start = gene_start - s0.downstream
		chk = True
		any_lower = False
		any_upper = False
		for i in range(len(timepoints)-2):
			idx = i-len(timepoints)-1
			win_start = win_end - s0.parameters[idx]*(timepoints[i+1] - timepoints[i])
			replicated = abs(s0.parameters[idx]-s1.parameters[idx])/s0.parameters[idx]<0.01
			converged = s0.status[idx]=='T'
			lower = s0.parameters[idx]<local_bound[idx][0]
			upper = s0.parameters[idx]>local_bound[idx][1]
			if win_end > gene_start: # Current window starts before final CPS
				any_lower = any_lower or lower
				any_upper - any_upper or upper
			chk = chk and replicated and converged and (not upper)
			
			done = True
			if win_start < start: win_start = start
			elif i == 7: win_start = start
			else: done = False

			if int(win_start) != int(win_end):
				elongation_rates.append(RateData(chrom,strand,gene,'elongation',int(win_start),int(win_end),s0.parameters[idx],replicated,converged,lower,upper,chk,''))

			if done: break
			else: win_end = win_start
	# Calculate tauC
	if strand == '+': distance = max(s0.tes)-s0.tss
	else: distance = s0.tss-min(s0.tes)
	tauC_0 = getTau(np.array(s0.parameters[-1*len(timepoints)-1:-3]),timepoints,np.array([distance]))[0]
	tauC_1 = getTau(np.array(s1.parameters[-1*len(timepoints)-1:-3]),timepoints,np.array([distance]))[0]
	converged = (tauC_0 % 5 > 0.01) and (tauC_0 % 5 < 4.99)
	elongation_rates.append(RateData(chrom,strand,gene,'tauC',gene_start,gene_end,tauC_0,abs(tauC_0-tauC_1)/tauC_0<0.01,converged,any_lower,any_upper,chk,''))

	# Contamination
	contamination = [RateData(chrom,strand,gene,n,gene_start,gene_end,s0.parameters[-i-1],abs(s0.parameters[-i-1] - s1.parameters[-i-1]) / s0.parameters[-i] < 0.01,s0.status[-i-1] == 'T',s0.parameters[-i-1] < local_bound[-i-1][0],s0.parameters[-i] > local_bound[-i-1][1],False,'') for i,n in enumerate(['contamination','unreleased','alpha'])]
	# Check Unreleased, contamination, and alpha dependencies
	# Contamination
	contamination[0].valid_dependencies = (contamination[1].replicated and contamination[1].converged and (not contamination[1].lower) and (not contamination[1].upper)) and (contamination[2].replicated and contamination[2].converged and (not contamination[2].lower) and (not contamination[2].upper))
	
	# Unreleased
	contamination[1].valid_dependencies = (contamination[0].replicated and contamination[0].converged and (not contamination[0].lower) and (not contamination[0].upper)) and (contamination[2].replicated and contamination[2].converged and (not contamination[2].lower) and (not contamination[2].upper))

	# Alpha
	contamination[2].valid_dependencies = (contamination[0].replicated and contamination[0].converged and (not contamination[0].lower) and (not contamination[0].upper)) and (contamination[1].replicated and contamination[1].converged and (not contamination[1].lower) and (not contamination[1].upper))

	output = initiation_rates + splice_rates + elongation_rates + contamination
	return output

from typing import Callable

def create_dataframe(data_sets:dict[str,list[OptimizerSolution]],timepoints:np.ndarray,bounds:Bounds,check:Callable[[list[OptimizerSolution]],list[RateData]]) -> pd.DataFrame:

	# Allocate lists for pandas dataframe
	lines = {'chromosome':[],'strand':[],'gene':[],'type':[],'start':[],'stop':[],'value':[],'replicated':[],'converged':[],'lower':[],'upper':[],'valid_dependencies':[],'event':[]}

	for q in data_sets.values():
		if len(q) < 2: continue
		try: data_list = check(q,timepoints,bounds)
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


def extend_dataframe(data_set:pd.DataFrame) -> pd.DataFrame:
	"""
	Creates a pandas dataframe containing calculated rates for spawnGs, spawnGb, drbGs,drbGb, and gene average enlongation rate (rate)
	
	Parameters:
	data_sets : pandas dataframe of skater rates
	
	Returns:
	pandas dataframe
	"""
	new_rows = []
	for gene,gene_df in data_set.groupby('gene'):
		# Calculate pairwise combination rates
		gene_df.set_index('type',inplace=True)
		for x,y in [('spawn','Gs'),('spawn','Gb'),('drb','Gs'),('drb','Gb')]:
			flag = min(gene_df.loc[x,'flag'],gene_df.loc[y,'flag'])
			value = gene_df.loc[x,'value']*gene_df.loc[y,'value']
			new_rows.append({'chromosome':gene_df.loc[x,'chromosome'],'strand':gene_df.loc[x,'strand'],'gene':gene,'type':x+y,'start':gene_df.loc[x,'start'],'stop':gene_df.loc[x,'stop'],'value':value,'flag':flag})
		new_rows.append({'chromosome':gene_df.loc['tauC','chromosome'],'strand':gene_df.loc['tauC','strand'],'gene':gene,'type':'rate','start':gene_df.loc['tauC','start'],'stop':gene_df.loc['tauC','stop'],'value':(gene_df.loc['tauC','stop']-gene_df.loc['tauC','start'])/gene_df.loc['tauC','value'],'flag':gene_df.loc['tauC','flag']})
	return pd.DataFrame(new_rows)