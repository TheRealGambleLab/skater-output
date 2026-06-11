import numpy as np

from formats import OptimizerSolution

from .utilities import ConvergeError, RateData, overlap, define_events

def check(solutions:list[OptimizerSolution]) -> list[RateData]:
	# Convert scores into total RSS
	for x in solutions: x.scores = np.sum(x.scores)
	
	# Sort arguments based on RSS
	solutions.sort(key=lambda x: x.scores)
	s0 = solutions[0]
	s1 = solutions[1]
	if len(s0.empirics) == 0: s0.empirics = np.nan*s0.parameters
	
	# Determine if solutions have converged
	if (s1.scores - s0.scores) > 0.001*s0.scores: raise ConvergeError()

	# Get fixed values
	chrom = s0.chrom
	strand = s0.strand
	gene = s0.gene
	if strand == '+': 
		gene_start = s0.tss
		gene_end = max(s0.tes)
		rate_start = s0.tss
		rate_end = min(s0.tes)
	else: 
		gene_start = min(s0.tes)
		gene_end = s0.tss
		rate_start = max(s0.tes)
		rate_end = s0.tss

	# Iterate through parameters:
	g = RateData(chrom,strand,gene,'g',gene_start,gene_end,s0.parameters[0],abs(s0.parameters[0] - s1.parameters[0]) / s0.parameters[0] < 0.01,s0.status[0] == 'T',s0.parameters[0] < 1.01*10**-5, s0.parameters[0] > 0.99*10**3,True,'',s0.empirics[0])
	p = RateData(chrom,strand,gene,'rate',rate_start,rate_end,s0.parameters[-1],abs(s0.parameters[-1] - s1.parameters[-1]) / s0.parameters[-1] < 0.01,s0.status[-1] == 'T',s0.parameters[-1] < 1.01*10, s0.parameters[-1] > 0.99*15000,True,'',s0.empirics[-1])

	# Introns / CPS
	splice_rates = [RateData(chrom,strand,gene,'splice',s0.introns[i][0],s0.introns[i][1],s0.parameters[j],abs(s0.parameters[j] - s1.parameters[j]) / s0.parameters[j] < 0.01,s0.status[j] == 'T',s0.parameters[j] < 1.01*10**-5,s0.parameters[j] > 0.99*10**3,False,'',s0.empirics[j]) for i,j in enumerate(np.arange(1,1+len(s0.introns)))] + [RateData(chrom,strand,gene,'cleave',s0.tes[i],s0.tes[i]+1,s0.parameters[j],abs(s0.parameters[j] - s1.parameters[j]) / s0.parameters[j] < 0.01,s0.status[j] == 'T',s0.parameters[j] < 1.01*10**-5,s0.parameters[j] > 0.99*10**3,False,'',s0.empirics[j]) for i,j in enumerate(np.arange(1+len(s0.introns),1+len(s0.introns)+len(s0.tes)))]
	
	# Find intron dependencies
	temp = overlap(s0.introns,s0.tes)
	for x in temp:
		# Calculate event code
		chk = any([splice_rates[i].replicated and splice_rates[i].converged and not splice_rates[i].upper for i in x])
		for i in x: splice_rates[i].valid_dependencies = chk

	events = define_events(s0.introns,s0.tes,temp,s0.strand == '-')
	for i,e in enumerate(events): splice_rates[i].event = e

	output = [g,p]+splice_rates
	return output