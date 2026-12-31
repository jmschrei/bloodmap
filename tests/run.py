"""End-to-end tests of a bloodmap binary on a small random genome.

usage: python3 tests/run.py path/to/bloodmap [threads] [-k WORD] [--first]

Reads are simulated from known fragments, so no other mapper is needed. Every function whose name begins with `test_` in the
files `test_*.py` is a test. It runs in a folder of its own that is removed at the end, and has its own random numbers. `threads`
is the number that bloodmap uses, 4 if none is given; -k runs only the tests with WORD in their names; --first stops after the first test
that fails, and names it.
"""

import argparse
import importlib
import multiprocessing
import os
import random
import shutil
import sys
import tempfile
import traceback

import common

AT_ONCE = 4


def run(test):
	"""Runs one test, and returns its name and the results of its checks."""
	module, function = test
	name = f'{module}.{function}'
	folder = os.path.join(common.data.folder, name)
	os.mkdir(folder)
	os.chdir(folder)
	random.seed(name)
	common.results.clear()
	try:
		getattr(importlib.import_module(module), function)()
	except Exception:
		common.check(name + ' runs to its end', False, traceback.format_exc())
	return name, list(common.results)


def main():
	parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.add_argument('binary')
	parser.add_argument('threads', nargs='?', type=int, default=4)
	parser.add_argument('-k', dest='word', default='')
	parser.add_argument('--first', action='store_true')
	args = parser.parse_args()
	here = os.path.dirname(os.path.abspath(__file__))
	tests = []
	for file in sorted(os.listdir(here)):
		if file.startswith('test_') and file.endswith('.py'):
			module = file[:-3]
			names = vars(importlib.import_module(module))
			tests += [(module, x) for x in names if x.startswith('test_') and args.word in f'{module}.{x}']
	folder = tempfile.mkdtemp(prefix='bloodmap-test-')
	failed = done = 0
	try:
		common.prepare(os.path.abspath(args.binary), args.threads, folder)
		with multiprocessing.get_context('fork').Pool(AT_ONCE) as pool:
			for name, results in pool.imap(run, tests):
				if not results:
					results = [(name + ' checks something', False, '')]
				for what, good, note in results:
					print('ok    ' if good else 'FAIL  ', what, '' if good else f'\n      {note}', sep='')
					failed += not good
					done += 1
				if args.first and failed:
					print('stopped after', name)
					pool.terminate()
					break
	finally:
		shutil.rmtree(folder)
	print(f'{failed} of {done} checks failed' if failed else f'all {done} checks passed')
	return bool(failed)


if __name__ == '__main__':
	sys.exit(main())
