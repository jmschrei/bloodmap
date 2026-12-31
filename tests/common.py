"""What the tests share: simulated reads and their true places, runs of the program, and small readers and writers of files."""

import os
import random
import subprocess
import types

FLIP = str.maketrans('ACGTN', 'TGCAN')
READ = 50
BARCODE = 16
PEAK_OPTIONS = ['--genome-size', '710000', '--peak-pvalue', '0.01']

data = types.SimpleNamespace()
"""The simulated data, see `prepare`."""

results = []
"""What the checks of the running test found: name, whether it is good, note."""


def check(name, good, note=''):
	"""Notes the result of a check. The note is shown if it fails."""
	results.append((name, bool(good), note))


def bloodmap(*args, fails=False, **more):
	"""Runs the program, and checks whether it succeeds or, with `fails`, stops with a message."""
	p = subprocess.run([data.binary, *map(str, args)], capture_output=True, text=True, **more)
	if (p.returncode != 0) != fails:
		check('exit code of ' + ' '.join(map(str, args)), False, p.stderr[-300:])
	return p


def raw_run(*args, **more):
	"""Runs the program with bytes in and out, without a check."""
	return subprocess.run([data.binary, *map(str, args)], capture_output=True, **more)


def last_line(p):
	return p.stderr.strip().split('\n')[-1]


def stops(p, says=''):
	"""Whether a run stopped with a message of its own that holds `says`."""
	return p.returncode == 1 and 'bloodmap: ' in p.stderr and says in p.stderr


def refused(name, *args, says=''):
	"""Checks that a run stops with a message, and neither writes nor leaves a file."""
	before = {x: os.path.getmtime(x) for x in os.listdir()}
	p = bloodmap(*args, fails=True)
	after = {x: os.path.getmtime(x) for x in os.listdir()}
	check(name + ' is refused', stops(p, says) and before == after, last_line(p))


def flip(s):
	"""The reverse complement."""
	return s.translate(FLIP)[::-1]


def read_bytes(path):
	with open(path, 'rb') as f:
		return f.read()


def write_bytes(path, content):
	with open(path, 'wb') as f:
		f.write(content)


def rows(path):
	"""The fields of each line."""
	with open(path) as f:
		return [x.rstrip('\n').split('\t') for x in f]


def write_rows(path, lines):
	with open(path, 'w') as f:
		f.writelines('\t'.join(map(str, x)) + '\n' for x in lines)


def write_reads(path, reads, fasta=False, wrap=0, end='\n', opener=open):
	"""Writes (name, bases, qualities) as FASTQ or FASTA."""

	def cut(x):
		return end.join(x[i : i + wrap] for i in range(0, len(x), wrap)) if wrap else x

	with opener(path, 'wt', newline='') as f:
		for name, bases, qualities in reads:
			if fasta:
				f.write(f'>{name}{end}{cut(bases)}{end}')
			else:
				f.write(f'@{name}{end}{cut(bases)}{end}+{end}{cut(qualities)}{end}')


def write_genome(path, genome, comment=''):
	with open(path, 'w') as f:
		for name, s in genome.items():
			f.write(f'>{name}{comment}\n' + '\n'.join(s[i : i + 60] for i in range(0, len(s), 60)) + '\n')


def places(path, columns=3):
	"""The fragments of a file as a set: sequence, start, end and, with four columns, barcode."""
	return {(x[0], int(x[1]), int(x[2]), *x[3:columns]) for x in rows(path)}


def spans(lines):
	"""Sequence, start and end of each line, in order."""
	return [(x[0], int(x[1]), int(x[2])) for x in lines]


def check_found(name, got, want, least=0.99, wrong=0.01):
	"""Checks that a share `least` of `want` is in `got`, and little else."""
	both = len(got & want)
	extra = len(got - want)
	check(name, both >= least * len(want) and extra <= wrong * len(want), f'{both} of {len(want)}, {extra} wrong')


def simulate_pairs(genome, count, sizes, lengths=(READ, READ), behind='', edge=100):
	"""Pairs from random fragments, as first reads, second reads and the true (sequence, start, end, whether the first is forward).

	`behind` is the sequence that follows the end of a fragment.
	"""
	first, second, truth = [], [], []
	for i in range(count):
		name = random.choice(list(genome))
		size = random.randint(*sizes)
		at = random.randint(edge, len(genome[name]) - size - edge)
		piece = genome[name][at : at + size]
		forward = random.random() < 0.5
		ends = (piece, flip(piece)) if forward else (flip(piece), piece)
		for reads, s, length in zip((first, second), ends, lengths):
			s = (s + behind)[:length]
			reads.append((f'r{i}', s, 'F' * len(s)))
		truth.append((name, at, at + size, forward))
	return first, second, truth


def prepare(binary, threads, folder):
	"""Simulates a genome, its index, and 4,000 pairs of reads from 20 cells, in `folder`.

	Leaves in `data` the genome, the reads (`one`, `two`, `codes`) and true places (`truth`, with the barcode and whether the
	first read is forward), the paths of the files, and options: `pair` and `barcodes` name the reads, and
	`mapping` is what every run that maps needs; `settings` is the same without the command.
	"""
	random.seed(7)
	d = data
	d.binary, d.threads, d.folder = binary, str(threads), folder
	d.genome = {n: ''.join(random.choices('ACGT', k=size)) for n, size in (('chrA', 400000), ('chrB', 250000), ('chrC', 60000))}
	d.reference = os.path.join(folder, 'ref.fa')
	write_genome(d.reference, d.genome, ' a comment')
	d.index = os.path.join(folder, 'ref.bloodmap')
	bloodmap('index', '-r', d.reference, '-o', d.index, '-t', threads)
	d.settings = ['-x', data.index, '-t', d.threads]
	d.mapping = ['map', *d.settings]

	d.cells = [''.join(random.choices('ACGT', k=BARCODE)) for _ in range(20)]
	d.one, d.two, places_ = simulate_pairs(d.genome, 4000, (60, 600))
	for i in range(0, len(d.one), 5):
		name, s, q = d.one[i]
		p = random.randrange(10, 40)
		d.one[i] = (name, s[:p] + random.choice([c for c in 'ACGT' if c != s[p]]) + s[p + 1 :], q)
	d.one = [(n, s, q[:-1] + '#') for n, s, q in d.one]
	drawn = [random.choice(d.cells) for _ in d.one]
	d.codes = [(n, c, 'F' * BARCODE) for (n, _, _), c in zip(d.one, drawn)]
	d.truth = [(n, a, b, c, forward) for (n, a, b, forward), c in zip(places_, drawn)]
	d.reads1, d.reads2, d.reads_b = (os.path.join(folder, x) for x in ('1.fq', '2.fq', 'b.fq'))
	for path, reads in ((d.reads1, d.one), (d.reads2, d.two), (d.reads_b, d.codes)):
		write_reads(path, reads)
	d.single = ['-1', d.reads1]
	d.pair = [*d.single, '-2', d.reads2]
	d.barcodes = ['-b', d.reads_b]

	d.bulk, d.by_cell = os.path.join(folder, 'bulk.bed'), os.path.join(folder, 'cell.bed')
	bloodmap(*d.mapping, *d.pair, '-o', d.bulk)
	bloodmap(*d.mapping, *d.pair, *d.barcodes, '-o', d.by_cell)
	if results:
		raise SystemExit('the simulated data cannot be made: ' + str(results))
