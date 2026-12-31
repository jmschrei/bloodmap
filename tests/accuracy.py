"""Accuracy of bloodmap on simulated reads whose places are known.

usage: python3 tests/accuracy.py BLOODMAP GENOME.fa [--length 50] [--chromap CHROMAP]

Pairs of ATAC-seq reads are drawn evenly from the genome, with errors and with adapters where a fragment is shorter than a
read. The barcode of a pair is its number, so that every line of the output can be traced to its true place. The table says
how many of the pairs were placed right (both ends within 10 bases), and how many of the lines written are at a wrong place.
Needs numpy. An index is built unless --index names one.
"""

import argparse
import os
import subprocess
import tempfile

import numpy as np

ADAPTER = b'CTGTCTCTTATACACATCTCCGAGCCCACGAGACTAAGGCGAATCTCGTATGCCGTCTTCTGCTTG' + b'A' * 400
BASES = np.frombuffer(b'ACGT', np.uint8)
CODE_LENGTH = 16
NEAR = 10


def read_genome(path):
	"""Names, starts and lengths of the sequences of a FASTA file, and all their bases in one array."""
	raw = np.fromfile(path, np.uint8)
	heads = np.flatnonzero(raw == ord('>'))
	names, lengths, parts = [], [], []
	for head, end in zip(heads, [*heads[1:], len(raw)]):
		first = head + int(np.flatnonzero(raw[head : head + 1000] == 10)[0])
		bases = raw[first + 1 : end]
		bases = bases[bases > 32] & 0xDF
		names.append(raw[head + 1 : first].tobytes().split()[0].decode())
		lengths.append(len(bases))
		parts.append(bases)
	lengths = np.array(lengths)
	return names, np.cumsum(lengths) - lengths, lengths, np.concatenate(parts)


def draw_fragments(rng, starts, lengths, bases, count):
	"""Starts and sizes of `count` fragments that lie within one sequence and hold no N at their ends and middle."""
	known = np.zeros(256, bool)
	known[BASES] = True
	places, sizes = [], []
	while sum(map(len, places)) < count:
		n = 2 * count
		kind = rng.random(n)
		size = np.select([kind < 0.5, kind < 0.85], [rng.normal(75, 25, n), rng.normal(200, 35, n)], rng.normal(400, 80, n))
		size = size.astype(int).clip(36, 1500)
		place = rng.integers(0, len(bases), n)
		home = np.searchsorted(starts, place, 'right') - 1
		inside = place + size <= starts[home] + lengths[home]
		place, size = place[inside], size[inside]
		good = known[bases[place]] & known[bases[place + size - 1]] & known[bases[place + size // 2]]
		places.append(place[good])
		sizes.append(size[good])
	return np.concatenate(places)[:count], np.concatenate(sizes)[:count]


def sequence(rng, bases, place, size, forward, length, errors, gaps):
	"""The reads of `length` bases from one end of each fragment, running into the adapter behind its other end."""
	flip = np.full(256, ord('N'), np.uint8)
	flip[BASES] = BASES[::-1]
	step = np.arange(length + 8)
	at = np.where(forward[:, None], place[:, None] + step, (place + size)[:, None] - 1 - step).clip(0, len(bases) - 1)
	reads = np.where(forward[:, None], bases[at], flip[bases[at]])
	beyond = step - size[:, None]
	adapter = np.frombuffer(ADAPTER, np.uint8)
	reads = np.where(beyond >= 0, adapter[beyond.clip(0, len(adapter) - 1)], reads)
	for i in np.flatnonzero(rng.random(len(reads)) < gaps * length):
		p, k = rng.integers(5, length - 5), min(rng.geometric(0.6), 4)
		row = reads[i].copy()
		if rng.random() < 0.5:
			reads[i, p:-k] = row[p + k :]
		else:
			reads[i, p + k :] = row[p:-k]
			reads[i, p : p + k] = rng.choice(BASES, k)
	reads = reads[:, :length]
	wrong = rng.random(reads.shape) < errors
	number = np.zeros(256, np.uint8)
	number[BASES] = range(4)
	reads[wrong] = BASES[(number[reads[wrong]] + rng.integers(1, 4, wrong.sum())) % 4]
	return reads


def write_reads(path, codes, reads):
	"""A FASTQ file with the barcodes as names."""
	n, length = reads.shape
	column = lambda text: np.broadcast_to(np.frombuffer(text, np.uint8), (n, len(text)))
	np.hstack([column(b'@'), codes, column(b'\n'), reads, column(b'\n+\n'), column(b'F' * length), column(b'\n')]).tofile(path)


def score(path, names, homes, first, last):
	"""Percent of the pairs placed right, and of the lines at a wrong place."""
	code = np.zeros(256, np.int64)
	code[BASES] = range(4)
	index = {name: i for i, name in enumerate(names)}
	with open(path) as f:
		rows = [line.split('\t')[:4] for line in f]
	if not rows:
		return 0.0, float('nan')
	text = np.frombuffer(''.join(r[3] for r in rows).encode(), np.uint8).reshape(-1, CODE_LENGTH)
	pair = code[text] @ (4 ** np.arange(CODE_LENGTH)[::-1])
	home = np.array([index[r[0]] for r in rows]) == homes[pair]
	left = np.abs(np.array([int(r[1]) for r in rows]) - first[pair]) <= NEAR
	right = np.abs(np.array([int(r[2]) for r in rows]) - last[pair]) <= NEAR
	return 100 * (home & left & right).sum() / len(first), 100 * (1 - (home & (left | right)).mean())


def main():
	p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	p.add_argument('bloodmap')
	p.add_argument('genome')
	p.add_argument('--pairs', type=int, default=200000)
	p.add_argument('--length', type=int, default=50, help='bases of the first mate')
	p.add_argument('--length2', type=int, help='bases of the second mate, if they differ')
	p.add_argument('--errors', type=float, default=0.002, help='substitutions per base')
	p.add_argument('--gaps', type=float, default=0.0001, help='insertions and deletions per base')
	p.add_argument('--threads', default='8')
	p.add_argument('--index', help='index of the genome')
	p.add_argument('--options', default='', help='more options for mapping')
	p.add_argument('--chromap', help='a chromap program to run on the same reads')
	p.add_argument('--chromap-index')
	p.add_argument('--seed', type=int, default=1)
	a = p.parse_args()
	program, genome = os.path.abspath(a.bloodmap), os.path.abspath(a.genome)
	rng = np.random.default_rng(a.seed)
	names, starts, lengths, bases = read_genome(genome)
	place, size = draw_fragments(rng, starts, lengths, bases, a.pairs)
	forward = rng.random(a.pairs) < 0.5
	homes = np.searchsorted(starts, place, 'right') - 1
	first = place - starts[homes]
	codes = BASES[(np.arange(a.pairs)[:, None] >> (2 * np.arange(CODE_LENGTH)[::-1])) & 3]
	with tempfile.TemporaryDirectory(prefix='bloodmap-accuracy-') as folder:
		at = lambda name: os.path.join(folder, name)
		write_reads(at('1.fq'), codes, sequence(rng, bases, place, size, forward, a.length, a.errors, a.gaps))
		write_reads(at('2.fq'), codes, sequence(rng, bases, place, size, ~forward, a.length2 or a.length, a.errors, a.gaps))
		write_reads(at('b.fq'), codes, codes)
		reads = ['-1', at('1.fq'), '-2', at('2.fq'), '-b', at('b.fq'), '-t', a.threads, *a.options.split()]
		index = a.index or at('genome.bloodmap')
		if not a.index:
			subprocess.run([program, 'index', '-r', genome, '-o', index, '-t', a.threads], check=True, capture_output=True)
		runs = {'bloodmap': [program, 'map', '-x', index]}
		if a.chromap:
			index = a.chromap_index or at('chromap.index')
			if not a.chromap_index:
				subprocess.run([a.chromap, '-i', '-r', genome, '-o', index], check=True, capture_output=True)
			runs['chromap'] = [a.chromap, '-x', index, '-r', genome]
		print(f'{"program":<10}{"placed right":>14}{"wrong lines":>14}')
		for name, command in runs.items():
			done = subprocess.run([*command, *reads, '-o', at('out.bed')], capture_output=True, text=True)
			if done.returncode:
				print(f'{name:<10} exit {done.returncode}: {done.stderr.strip().splitlines()[-1]}')
				continue
			right, wrong = score(at('out.bed'), names, homes, first, first + size)
			print(f'{name:<10}{right:>13.2f}%{wrong:>13.3f}%')


if __name__ == '__main__':
	main()
