import yaml
import logging
import argparse
import numpy as np

from pathlib import Path

from formats import Bounds

from src.output import outputDataframe

def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('--out','-o',help='path to save output file')
	parser.add_argument('--config','-c',help='path to config file')
	parser.add_argument('--Gs_lb',required=False,type=float,help='lower bound for Gs')
	parser.add_argument('--Gs_ub',required=False,type=float,help='upper bound for Gs')
	parser.add_argument('--Gb_lb',required=False,type=float,help='lower bound for Gb')
	parser.add_argument('--Gb_ub',required=False,type=float,help='upper bound for Gb')
	parser.add_argument('--spawn_lb',required=False,type=float,help='lower bound for spawn rate')
	parser.add_argument('--spawn_ub',required=False,type=float,help='upper bound for spawn rate')	
	parser.add_argument('--drb_lb',required=False,type=float,help='lower bound for drb release rate')
	parser.add_argument('--drb_ub',required=False,type=float,help='upper bound for drb release rate')
	parser.add_argument('--splice_lb',required=False,type=float,help='lower bound for splicing rates')
	parser.add_argument('--splice_ub',required=False,type=float,help='upper bound for splicing rates')
	parser.add_argument('--cleave_lb',required=False,type=float,help='lower bound for cleavage rate')
	parser.add_argument('--cleave_ub',required=False,type=float,help='upper bound for cleavage rate')
	parser.add_argument('--elongation_lb',required=False,type=float,help='lower bound for elongation rate')
	parser.add_argument('--elongation_ub',required=False,type=float,help='upper bound for elongation rate')
	parser.add_argument('--alpha_lb',required=False,type=float,help='lower bound for alpha')
	parser.add_argument('--alpha_ub',required=False,type=float,help='upper bound for alpha')
	parser.add_argument('--contamination_lb',required=False,type=float,help='lower bound for contamination')
	parser.add_argument('--contamination_ub',required=False,type=float,help='upper bound for contamination')
	args = parser.parse_args()

	logger = logging.getLogger('__main__')
	hdr = logging.StreamHandler()
	fmt = logging.Formatter('%(asctime)s\t%(message)s','%Y-%m-%d %H:%M:%S')
	hdr.setFormatter(fmt)
	logger.addHandler(hdr)
	logger.setLevel('INFO')

	with open(args.config,'r') as file:
		config = yaml.safe_load(file)

	# Define bounds
	bounds = Bounds
	# gs
	if args.Gs_lb != None: lb = args.Gs_lb
	else: lb = bounds.gs[0]*1.01
	if args.Gs_ub != None: ub = args.Gs_ub
	else: ub = bounds.gs[1]*0.99
	bounds.gs = (lb,ub)
	# gb
	if args.Gb_lb != None: lb = args.Gb_lb
	else: lb = bounds.gb[0]*1.01
	if args.Gb_ub != None: ub = args.Gb_ub
	else: ub = bounds.gb[1]*0.99
	bounds.gb = (lb,ub)
	# spawn
	if args.spawn_lb != None: lb = args.spawn_lb
	else: lb = bounds.spawn[0]*1.01
	if args.spawn_ub != None: ub = args.spawn_ub
	else: ub = bounds.spawn[1]*0.99
	bounds.spawn = (lb,ub)
	# drb
	if args.drb_lb != None: lb = args.drb_lb
	else: lb = bounds.drb[0]*1.01
	if args.drb_ub != None: ub = args.drb_ub
	else: ub = bounds.drb[1]*0.99
	bounds.drb = (lb,ub)
	# splice
	if args.splice_lb != None: lb = args.splice_lb
	else: lb = bounds.splice[0]*1.01
	if args.splice_ub != None: ub = args.splice_ub
	else: ub = bounds.splice[1]*0.99
	bounds.splice = (lb,ub)
	# cleave
	if args.cleave_lb != None: lb = args.cleave_lb
	else: lb = bounds.gb[0]*1.01
	if args.cleave_ub != None: ub = args.cleave_ub
	else: ub = bounds.cleave[1]*0.99
	bounds.cleave = (lb,ub)
	# elongation
	if args.elongation_lb != None: lb = args.elongation_lb
	else: lb = bounds.elongation[0]*1.01
	if args.elongation_ub != None: ub = args.elongation_ub
	else: ub = bounds.elongation[1]*0.99
	bounds.elongation = (lb,ub)
	# alpha
	if args.alpha_lb != None: lb = args.alpha_lb
	else: lb = bounds.alpha[0]*1.01
	if args.alpha_ub != None: ub = args.alpha_ub
	else: ub = min(np.array(config['experimental']['gamma']))*0.99
	bounds.alpha = (lb,ub)
	# contamination
	if args.contamination_lb != None: lb = args.contamination_lb
	else: lb = bounds.contamination[0]*1.01
	if args.contamination_ub != None: ub = args.contamination_ub
	else: ub = bounds.contamination[1]*0.99
	bounds.contamination = (lb,ub)

	outputDataframe(Path(args.config),Path(args.out),bounds)

if __name__ == '__main__':
	main()