#!/usr/bin/env python
import pickle
import json
import time
import gzip
import os
from optparse import OptionParser

import uproot
#uproot.open.defaults["xrootd_handler"] = uproot.MultithreadedXRootDSource

import numpy as np
from coffea import processor
from coffea.util import load, save
from libs.mycoffeav2 import CustomNanoAODSchema, AK15SubJet, AK15Jet

import warnings
import time
warnings.filterwarnings("ignore")
start_time = time.time()

class Prefetch(processor.ProcessorABC):
	"""Read the chunk's file sequentially into page cache before NanoEvents'
	lazy per-branch reads (many small NFS requests) start."""
	def __init__(self, inner):
		self.inner = inner
	@property
	def accumulator(self):
		return self.inner.accumulator
	def process(self, events):
		fn = events.metadata['filename']
		with open(fn, 'rb', buffering=0) as f:
			while f.read(8 << 20):
				pass
		return self.inner.process(events)
	def postprocess(self, acc):
		return self.inner.postprocess(acc)

def run(processor_instance, samplefiles):
	fileslice = slice(None)
	for dataset, info in samplefiles.items():
		filelist = {}
		if options.dataset:
			if not any(_dataset in dataset for _dataset in options.dataset.split(',')): continue
		print('Processing:',dataset)
		files = []
		for file in info['files'][fileslice]:
			files.append(file)
		filelist[dataset] = files
	
		tstart = time.time()
		output = processor.run_uproot_job(filelist,
										  'Events',
										  processor_instance=processor_instance,
										  executor=processor.futures_executor,
										  executor_args={'schema': CustomNanoAODSchema, 
														 'workers': options.workers,
														 'skipbadfiles': False},
										  ) 
		
		os.system("mkdir -p hists/"+options.processor)
		save(output,'hists/'+options.processor+'/'+dataset+'.futures')		
		dt = time.time() - tstart
		nworkers = options.workers
		print("%.2f us*cpu overall" % (1e6*dt*nworkers, ))

if __name__ == '__main__':
	parser = OptionParser()
	parser.add_option('-p', '--processor', help='processor', dest='processor')
	parser.add_option('-m', '--metadata', help='metadata', dest='metadata')
	parser.add_option('-d', '--dataset', help='dataset', dest='dataset')
	parser.add_option('-w', '--workers', help='Number of workers to use for multi-worker executors (e.g. futures or condor)', dest='workers', type=int, default=8)
	(options, args) = parser.parse_args()
	
	processor_instance=Prefetch(load('data/'+options.processor+'.processor'))
	with gzip.open("metadata/"+options.metadata+".json.gz") as fin:
		samplefiles = json.load(fin)
	run(processor_instance, samplefiles)

print('Total time: ', str(time.time()-start_time), ' seconds')
