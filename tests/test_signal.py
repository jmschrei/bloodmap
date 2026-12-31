"""Signal files, figwig and bigWig, against what a simple computation says."""

import random

from common import PEAK_OPTIONS, bloodmap, check, data, read_bytes, rows, simulate_pairs, spans, write_genome, write_reads, write_rows
from expected import (
	GENOME_SIZE,
	HOLES,
	P_VALUE,
	fragments,
	hits,
	per_base,
	read_bigwig,
	read_figwig,
	simple_peaks,
	spread,
	summary_of,
)


def test_signal():
	bloodmap(*data.mapping, *data.pair, '-o', 'x.bed', '--signal', 'x.fw')
	want = per_base(rows('x.bed'))
	check('cut sites', read_figwig('x.fw')[1] == want, f'{len(want)} bases')
	bloodmap(*data.mapping, *data.pair, '-o', 'y.bed', '--signal', 'x.fw', '--shift', '-3,+7')
	shifted = [(x[0], int(x[1]) - 3, int(x[2]) + 7) for x in fragments()]
	check('--shift', read_figwig('x.fw')[1] == per_base(shifted) and set(spans(rows('y.bed'))) == set(shifted))


def check_bigwig(name, path, want):
	"""Checks the values, the names, the summaries and the figures of a bigWig file against the values of each sequence."""
	names, sizes, got, summaries, total = read_bigwig(path)
	check(f'{name}: values', got == want and any(map(any, want.values())))
	check(f'{name}: names', names == sorted(want) and sizes == {n: len(x) for n, x in want.items()})
	wrong = [n for n, x in summaries.items() if sorted(x) != sorted(summary_of(want, n))]
	check(f'{name}: summaries', not wrong and 1024 in summaries, f'{wrong} of {list(summaries)}')
	flat = [v for x in want.values() for v in x]
	check(f'{name}: figures', total == (len(flat), min(flat), max(flat), sum(flat), sum(v * v for v in flat)), str(total))


def test_bigwig():
	bloodmap(*data.mapping, *data.pair, '--signal', 'x.bw')
	check_bigwig('bigWig', 'x.bw', spread(fragments(), 1))
	more = ['--signal-stranded', '--call-peaks', 'x.np', *PEAK_OPTIONS]
	bloodmap('map', '-x', data.index, '-t', '1', *data.pair, '--signal', 'y.bw,x.fw', *more)
	check('bigWig beside other outputs', read_bytes('x.bw') == read_bytes('y.bw'))
	check('stranded figwig beside a bigWig', read_figwig('x.fw')[0] == ['cuts.+', 'cuts.-'])
	for x in ('1.fq', '2.fq'):
		write_reads(x, [('r', 'ACGT' * 12, 'F' * 48)])
	bloodmap(*data.mapping, '-1', '1.fq', '-2', '2.fq', '--signal', 'x.bw')
	_, _, got, _, total = read_bigwig('x.bw')
	check('bigWig without a cut', got == {n: [0] * len(s) for n, s in data.genome.items()} and total[1:] == (0, 0, 0, 0))


def test_bigwig_of_many_sequences():
	"""More sequences than a node of the tree of names or of the index holds, not in the order of their names."""
	genome = {f'contig{i}': ''.join(random.choices('ACGT', k=random.randint(400, 1500))) for i in range(700)}
	write_genome('many.fa', genome)
	bloodmap('index', '-r', 'many.fa', '-o', 'many.bloodmap')
	one, two, _ = simulate_pairs(genome, 3000, (60, 200))
	write_reads('1.fq', one)
	write_reads('2.fq', two)
	bloodmap('map', '-x', 'many.bloodmap', '-1', '1.fq', '-2', '2.fq', '-o', 'x.bed', '--signal', 'x.bw')
	check_bigwig('bigWig of 700 sequences', 'x.bw', spread(rows('x.bed'), 1, genome))


def test_stranded_signal():
	bloodmap(*data.mapping, *data.pair, '--signal', 'x.fw', '--signal-stranded')
	want = {}
	for track, column, before in (('cuts.+', 1, 0), ('cuts.-', 2, 1)):
		for x in fragments():
			row = want.setdefault((x[0], int(x[column]) - before), {})
			row[track] = row.get(track, 0) + 1
	names, got = read_figwig('x.fw')
	check('stranded signal', names == ['cuts.+', 'cuts.-'] and got == want, f'{len(want)} bases')
	bloodmap(*data.mapping, *data.single, '-o', 'x.bed', '--signal', 'x.fw', '--signal-stranded')
	want = {}
	for x in rows('x.bed'):
		key, track = ((x[0], int(x[1])), 'cuts.+') if x[5] == '+' else ((x[0], int(x[2]) - 1), 'cuts.-')
		row = want.setdefault(key, {})
		row[track] = row.get(track, 0) + 1
	check('stranded signal of single reads', read_figwig('x.fw')[1] == want, f'{len(want)} bases')


def test_exclude():
	write_rows('holes.bed', HOLES)
	left = [x for x in fragments() if not hits(x, [*HOLES, ('chrC', 0, len(data.genome['chrC']))])]
	bloodmap(
		*data.mapping,
		*data.pair,
		'-o',
		'x.bed',
		'--exclude',
		'chrC,holes.bed',
		'--call-peaks',
		'x.np',
		*PEAK_OPTIONS,
		'--signal',
		'x.fw',
	)
	check(
		'--exclude and signal',
		read_figwig('x.fw')[1] == per_base(left) and 0 < len(left) < len(fragments()),
		f'{len(left)} fragments left',
	)
	check('--exclude leaves the fragments', read_bytes('x.bed') == read_bytes(data.bulk))
	check('--exclude and peaks', spans(rows('x.np')) == simple_peaks(left, GENOME_SIZE, P_VALUE))
