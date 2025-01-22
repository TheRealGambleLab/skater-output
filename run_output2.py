import logging
import argparse 

from pathlib import Path

from src.output import outputDataframe

def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('--out')
	parser.add_argument('--config')
	args = parser.parse_args()

	logger = logging.getLogger('__main__')
	hdr = logging.StreamHandler()
	fmt = logging.Formatter('%(asctime)s\t%(message)s','%Y-%m-%d %H:%M:%S')
	hdr.setFormatter(fmt)
	logger.addHandler(hdr)
	logger.setLevel('INFO')

	outputDataframe(Path(args.config),Path(args.out))

if __name__ == '__main__':
	main()