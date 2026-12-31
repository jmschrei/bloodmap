"""Breaks the program on purpose in many small ways, one at a time, and lists the changes that no test notices.

usage: python3 tests/mutate.py WORK [--files src/cuts/peaks.blood,...] [--share 0.1] [--workers 32] [--again OLD.jsonl] [--units]

Run it with `blood` on the PATH. WORK is a folder on a local disk: each worker has a copy of the source there. A change is tried
with the unit tests and then with those of the whole program, until one fails; --units leaves out the latter. Results go to
WORK/results.jsonl, one line per change: where it is, the changed line, how it ended, and the test that noticed it. Those that
ended as `survived` were noticed by none. Some of these change nothing that can be seen, such as the size of a buffer, so each has
to be judged. --again repeats only the survivors of an earlier run whose lines are still in the source.
"""

import argparse
import collections
import glob
import json
import os
import queue
import random
import re
import shutil
import signal
import subprocess
import threading

SWAPS = {
	'<': '<=',
	'<=': '<',
	'>': '>=',
	'>=': '>',
	'==': '!=',
	'!=': '==',
	'+': '-',
	'-': '+',
	'*': '/',
	'/': '*',
	'%': '*',
	'<<': '>>',
	'>>': '<<',
	'&': '|',
	'|': '&',
	'^': '|',
	'&&': '||',
	'||': '&&',
	'+=': '-=',
	'-=': '+=',
	'|=': '=',
	'..': '..1 + ',
}
"""What each operator becomes. They have spaces around them, except `..`."""

TOKENS = re.compile(
	r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])+\'|(?<= )(?:<<|>>|&&|\|\||[<>=!+\-|]=|[<>+\-*/%&|^])(?= )|\.\.|\b(?:true|false)\b'
	r'|(?<![\w.])\d+(?:\.\d+)?(?![\w.]|\.\d)|(?<=\bif )!?'
)
STATEMENT = re.compile(r'^\t+(?:[\w.\[\]]+(?: [-+|&^]?= |\().*[^{(,\[]|continue|break|return .*|return)$')
MEMORY = 8 << 20
"""Most address space of a process, in KiB: a broken program can ask for any amount."""

UNITS = ['blood', 'test']
WHOLE = ['python3', 'tests/run.py', './bloodmap', '4', '--first']

CORES = 5
"""Cores of a worker. Blood starts a thread for each core it may use, and spends most of its time on that if there are hundreds."""

LONGEST = 60
"""Seconds after which the tests of a change count as failed."""


def changes(path, text):
	"""Yields (file, line number, old line, new line)."""
	in_text = False
	for number, line in enumerate(text.split('\n'), 1):
		quotes = len(re.findall(r'(?<!\\)"', re.sub(r"'(?:\\.|[^'\\])'", "''", line)))
		if in_text or quotes % 2:
			in_text ^= bool(quotes % 2)
			continue
		code = line.strip()
		if not code or code.startswith(('///', '@', 'namespace', 'Choice {')):
			continue
		for m in TOKENS.finditer(line):
			x = m.group()
			if x[:1] in ('"', "'"):
				continue
			if x in SWAPS:
				if x == '..' and line[m.end() : m.end() + 1] in (']', ' ', ')'):
					continue
				new = SWAPS[x]
			elif x in ('true', 'false'):
				new = 'false' if x == 'true' else 'true'
			elif x == '!':
				new = ''
			elif x == '':
				new = '!'
				if re.match(r'[\w.]+(?:\([^()]*\))? \{', line[m.end() :]) is None:
					continue
			else:
				new = repr(round(float(x) * 1.1 + (float(x) == 0), 12)) if '.' in x else str(int(x) + 1)
			yield path, number, line, line[: m.start()] + new + line[m.end() :]
		if STATEMENT.match(line):
			yield path, number, line, re.match(r'\t+', line).group()


def limited(command, folder, seconds, cores):
	"""Runs a command on some cores with limits of memory, file size and time.

	Returns its exit code, None if it was stopped, and its output.
	"""
	line = f'ulimit -v {MEMORY}; ulimit -f 2000000; ulimit -c 0; ulimit -t 100; exec "$@"'
	env = {**os.environ, 'TMPDIR': os.path.join(folder, 'tmp'), 'XDG_CACHE_HOME': os.path.join(folder, 'cache')}
	log = os.path.join(folder, 'log')
	with open(log, 'wb') as out:
		p = subprocess.Popen(
			['taskset', '-c', ','.join(map(str, cores)), 'bash', '-c', line, 'x', *command],
			cwd=os.path.join(folder, 'src'),
			env=env,
			stdin=subprocess.DEVNULL,
			stdout=out,
			stderr=subprocess.STDOUT,
			start_new_session=True,
		)
		try:
			code = p.wait(seconds)
		except subprocess.TimeoutExpired:
			code = None
		for _ in range(3):
			for x in subprocess.run(['ps', '-s', str(p.pid), '-o', 'pid='], capture_output=True, text=True).stdout.split():
				try:
					os.kill(int(x), signal.SIGKILL)
				except ProcessLookupError:
					pass
		p.wait()
	with open(log, errors='replace') as f:
		return code, f.read()


def judge(folder, change, runs, cores):
	"""Makes one change in the copy of a worker, and returns how the tests `runs` end."""
	path, number, old, new = change
	file = os.path.join(folder, 'src', path)
	with open(file) as f:
		text = f.read()
	lines = text.split('\n')
	assert lines[number - 1] == old
	lines[number - 1] = new
	try:
		with open(file, 'w') as f:
			f.write('\n'.join(lines))
		code, said = limited(['blood', 'build', 'bloodmap.main', '-o', 'bloodmap'], folder, 300, cores)
		if code != 0:
			return {'state': 'invalid'}
		for command in runs:
			code, said = limited(command, folder, LONGEST, cores)
			if code != 0:
				failed = re.findall(r'^stopped after (\S+)|assert failed in bloodmap:bloodmap\.(.*?)#', said, re.M)
				return {'state': 'stopped' if code is None else 'noticed', 'by': ''.join(failed[0]) if failed else ''}
		return {'state': 'survived'}
	finally:
		with open(file, 'w') as f:
			f.write(text)
		shutil.rmtree(os.path.join(folder, 'tmp'), ignore_errors=True)
		os.mkdir(os.path.join(folder, 'tmp'))


def make_first(top, base, runs):
	"""Makes the folder of a worker, with the parts of the program built once, that all others begin from."""
	folder = os.path.join(base, 'first')
	shutil.rmtree(folder, ignore_errors=True)
	listed = subprocess.run(['git', 'ls-files', '-co', '--exclude-standard'], cwd=top, check=True, capture_output=True, text=True).stdout
	for name in listed.splitlines():
		if os.path.isfile(os.path.join(top, name)) and os.path.basename(name) != 'test_source.py':
			os.makedirs(os.path.dirname(os.path.join(folder, 'src', name)), exist_ok=True)
			shutil.copy2(os.path.join(top, name), os.path.join(folder, 'src', name))
	os.mkdir(os.path.join(folder, 'tmp'))
	for command in (['blood', 'build', 'bloodmap.main', '-o', 'bloodmap'], *runs):
		code, said = limited(command, folder, 600, sorted(os.sched_getaffinity(0))[:CORES])
		if code != 0:
			raise SystemExit('the unchanged source does not pass: ' + said[-2000:])
	return folder


def work(number, first, base, runs, todo, found, lock, out):
	folder = os.path.join(base, f'worker{number}')
	shutil.rmtree(folder, ignore_errors=True)
	shutil.copytree(first, folder)
	free = sorted(os.sched_getaffinity(0))
	cores = [free[(number * CORES + i) % len(free)] for i in range(CORES)]
	while True:
		try:
			change = todo.get_nowait()
		except queue.Empty:
			break
		path, line, old, new = change[:4]
		got = {'file': path, 'line': line, 'old': old.strip(), 'new': new.strip(), **judge(folder, change, runs, cores)}
		with lock:
			found.append(got)
			out.write(json.dumps(got) + '\n')
			out.flush()
	shutil.rmtree(folder)


def main():
	parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.add_argument('work')
	parser.add_argument('--files', default='')
	parser.add_argument('--share', type=float, default=1.0)
	parser.add_argument('--workers', type=int, default=32)
	parser.add_argument('--again')
	parser.add_argument('--units', action='store_true')
	args = parser.parse_args()
	top = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
	paths = sorted(os.path.relpath(x, top) for x in glob.glob(os.path.join(top, '**', '*.blood'), recursive=True))
	wanted = [x for x in args.files.split(',') if x]
	every = []
	for path in paths:
		if path.endswith('_tests.blood') or path == 'package.blood' or (wanted and path not in wanted):
			continue
		with open(os.path.join(top, path)) as f:
			every += changes(path, f.read())
	if args.again:
		with open(args.again) as f:
			old = [json.loads(x) for x in f]
		keep = collections.Counter((x['file'], x['old'], x['new']) for x in old if x['state'] == 'survived')
		every = [x for x in every if keep[x[0], x[2].strip(), x[3].strip()]]
	random.Random(1).shuffle(every)
	every = every[: round(len(every) * args.share)]
	print(f'{len(every)} changes', flush=True)
	todo, found, lock = queue.Queue(), [], threading.Lock()
	for x in every:
		todo.put(x)
	os.makedirs(args.work, exist_ok=True)
	runs = [UNITS] if args.units else [UNITS, WHOLE]
	first = make_first(top, args.work, runs)
	with open(os.path.join(args.work, 'results.jsonl'), 'w') as out:
		threads = [threading.Thread(target=work, args=(i, first, args.work, runs, todo, found, lock, out)) for i in range(args.workers)]
		for x in threads:
			x.start()
		for x in threads:
			x.join()
	for path in paths:
		here = [x for x in found if x['file'] == path and x['state'] != 'invalid']
		lost = [x for x in here if x['state'] == 'survived']
		if here:
			print(f'{path:<28}{len(here):>6} changes{len(lost):>6} not noticed')


if __name__ == '__main__':
	main()
