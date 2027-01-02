"""Counts per cell and peak, per cell and base, and the signal of groups of cells."""

import gzip
import itertools
import os
import random
import subprocess

from common import BARCODE, PEAK_OPTIONS, bloodmap, check, data, flip, read_bytes, rows, write_reads, write_rows
from common import spans
from expected import GENOME_SIZE, cell_fragments, fragments_per_cell, in_peaks, per_cell, read_figwig
from test_replicates import draw
from test_samples import table_of


def test_10x_matrix():
	args = [*data.pair, *data.barcodes, *PEAK_OPTIONS, '--min-cell-fragments', '200']
	bloodmap(*data.mapping, *args, '--peak-matrix', 'm.fw,folder/', '--call-peaks', 'x.np')
	check('files of the matrix', sorted(os.listdir('folder')) == ['barcodes.tsv.gz', 'features.tsv.gz', 'matrix.mtx.gz'])
	matrix, names, places_ = (
		gzip.decompress(read_bytes(f'folder/{x}')).decode().splitlines() for x in ('matrix.mtx.gz', 'barcodes.tsv.gz', 'features.tsv.gz')
	)
	cells, want = read_figwig('m.fw')
	check('cells of the matrix', names == cells)
	peaks = rows('x.np')
	check('peaks of the matrix', [x.split('\t')[2:] for x in places_] == [['Peaks', *x[:3]] for x in peaks])
	check('names of the peaks', all(x.split('\t')[:2] == [f'{n}:{a}-{b}'] * 2 for x, (n, a, b, *_) in zip(places_, peaks)))
	summits = [(x[0], int(x[1]) + int(x[9])) for x in peaks]
	counts = [tuple(map(int, x.split())) for x in matrix[3:]]
	check('head of the matrix', matrix[0] == '%%MatrixMarket matrix coordinate integer general' and matrix[1][0] == '%')
	check('size of the matrix', matrix[2] == f'{len(peaks)} {len(cells)} {len(counts)}')
	got = {}
	for peak, cell, n in counts:
		got.setdefault(summits[peak - 1], {})[names[cell - 1]] = n
	check('counts of the matrix', got == want and len(counts) == sum(map(len, want.values())) > 50, f'{len(counts)} counts')
	first = {x: read_bytes(f'folder/{x}') for x in os.listdir('folder')}
	bloodmap('map', '-x', data.index, '-t', '1', *args, '--peak-matrix', 'folder')
	check('the matrix again, with one thread', first == {x: read_bytes(f'folder/{x}') for x in os.listdir('folder')})


def test_cells():
	bloodmap(
		*data.mapping,
		*data.pair,
		*data.barcodes,
		'--call-peaks',
		'x.np',
		*PEAK_OPTIONS,
		'--peak-matrix',
		'm.fw',
		'--cell-signal',
		'c.fw',
		'--min-cell-fragments',
		'200',
	)
	cells, count = cell_fragments(), fragments_per_cell()
	kept = sorted(c for c in count if count[c] >= 200)
	peaks = [(x[0], int(x[1]), int(x[2]), int(x[1]) + int(x[9])) for x in rows('x.np')]
	names, got = read_figwig('m.fw')
	check(
		'cuts per cell and peak',
		names == kept and got == in_peaks(cells, kept, peaks) and 0 < len(kept) < 20,
		f'{len(kept)} cells',
	)
	names, got = read_figwig('c.fw')
	check('cuts per cell and base', names == kept and got == per_cell(cells, kept), f'{len(got)} bases')
	most = max(count.values())
	bloodmap(
		*data.mapping, *data.pair, *data.barcodes, '--cell-signal', 'c.fw', '--min-cell-fragments', most, '--shift', '-90,+95'
	)
	some = [c for c in count if count[c] == most]
	wide = [[x[0], int(x[1]) - 90, int(x[2]) + 95, x[3]] for x in cells]
	check('cells with a wide shift', read_figwig('c.fw')[1] == per_cell(wide, some), f'{len(some)} cells')


def test_cells_add_up():
	"""A single read cuts at one end only."""
	for name, reads in (('pairs', data.pair), ('single reads', data.single)):
		bloodmap(
			*data.mapping,
			*reads,
			*data.barcodes,
			'--call-peaks',
			'x.np',
			*PEAK_OPTIONS,
			'--signal',
			's.fw',
			'--cell-signal',
			'c.fw',
			'--peak-matrix',
			'm.fw',
			'--min-cell-fragments',
			'1',
		)
		pooled = {k: v['cuts'] for k, v in read_figwig('s.fw')[1].items()}
		got = {k: sum(v.values()) for k, v in read_figwig('c.fw')[1].items()}
		check(f'all cells add up to the signal, {name}', got == pooled, f'{sum(pooled.values())} cuts')
		peaks = rows('x.np')
		want = {
			(p[0], int(p[1]) + int(p[9])): sum(v for (n, i), v in pooled.items() if n == p[0] and int(p[1]) <= i < int(p[2]))
			for p in peaks
		}
		got = {k: sum(v.values()) for k, v in read_figwig('m.fw')[1].items()}
		check(
			f'all cells add up to the cuts in peaks, {name}',
			got == {k: v for k, v in want.items() if v} and want,
			f'{len(want)} peaks',
		)


def test_counts_over_255():
	"""One base with 400 cuts, 300 of them from one cell: more than uint8 holds in one track but not in the other."""
	first, second = data.cells[:2]
	deep = [(f'd{i}', data.genome['chrA'][5000 : 5100 + i], second if i >= 300 else first) for i in range(400)]
	write_reads('1.fq', [(n, s[:50], 'F' * 50) for n, s, _ in deep])
	write_reads('2.fq', [(n, flip(s)[:50], 'F' * 50) for n, s, _ in deep])
	write_reads('b.fq', [(n, c, 'F' * BARCODE) for n, _, c in deep])
	bloodmap(
		*data.mapping,
		'-1',
		'1.fq',
		'-2',
		'2.fq',
		'-b',
		'b.fq',
		'--genome-size',
		GENOME_SIZE,
		'--signal',
		's.fw',
		'--peak-matrix',
		'm.fw',
		'--cell-signal',
		'c.fw',
		'--min-cell-fragments',
		'50',
	)
	high = max(v['cuts'] for v in read_figwig('s.fw')[1].values())
	top = {c: max(v.get(c, 0) for v in read_figwig('m.fw')[1].values()) for c in (first, second)}
	check('counts over 255', 390 <= high <= 400 and top[first] > 255 > top[second] > 0, f'{high}, {sorted(top.values())}')
	check('counts over 255 per base', max(v.get(first, 0) for v in read_figwig('c.fw')[1].values()) >= 295)


def test_given_peaks():
	given = [(n, a, a + random.randint(200, 3000)) for n in data.genome for a in range(1000, len(data.genome[n]) - 4000, 9000)]
	write_rows('given.bed', [['track name=x'], ['# a comment'], ('chrX', 5, 10), *random.sample(given, len(given))])
	subprocess.run(['gzip', 'given.bed'], check=True)
	bloodmap(
		*data.mapping, *data.pair, *data.barcodes, '--use-peaks', 'given.bed.gz', '--peak-matrix', 'm.fw', '--min-cell-fragments', '200'
	)
	count = fragments_per_cell()
	kept = sorted(c for c in count if count[c] >= 200)
	names, got = read_figwig('m.fw')
	want = in_peaks(cell_fragments(), kept, [(n, a, b, (a + b) // 2) for n, a, b in given])
	check('counts in given peaks', names == kept and got == want, f'{len(want)} of {len(given)} peaks')


def test_counts_in_another_order():
	"""--chr-order changes the order of the peaks in tables and matrices, but not the cuts in a peak."""
	write_rows('order.txt', [['chrC'], ['chrA']])
	write_rows('groups.tsv', [[c, f'g{i % 3}'] for i, c in enumerate(data.cells)])
	for i in '01':
		write_rows(f'{i}.bed', draw([(name, at, 40) for name in data.genome for at in (9000, 20000, 31000)]))
	runs = {
		'matrix': (data.by_cell, ['--peak-matrix', 'm.fw', '--min-cell-fragments', '1']),
		'given peaks': (data.by_cell, ['--peak-matrix', 'm.fw', '--min-cell-fragments', '1']),
		'groups': (data.by_cell, ['--cell-groups', 'groups.tsv', '--group-counts', 'x.tsv']),
		'peaks of groups': (data.by_cell, ['--cell-groups', 'groups.tsv', '--group-peaks', 'folder', '--group-counts', 'x.tsv']),
		'samples': ('a=0.bed,b=1.bed', ['--group-counts', 'x.tsv']),
		'summits': (data.by_cell, ['--call-summits', '--peak-matrix', 'm.fw', '--min-cell-fragments', '1']),
	}
	for name, (files, more) in runs.items():
		got = []
		for order in ([], ['--chr-order', 'order.txt']):
			which = ['--use-peaks', 'given.bed'] if name == 'given peaks' else ['--call-peaks', 'x.np', *PEAK_OPTIONS]
			bloodmap('peaks', *data.settings, '--fragments', files, *which, *more, *order)
			if name == 'matrix':
				write_rows('given.bed', [x[:3] for x in rows('x.np')])
			table = sorted(rows('x.tsv')) if 'x.tsv' in more else read_figwig('m.fw')
			got.append((sorted(x[:3] for x in rows('x.np')), table))
		check(f'another order of sequences: {name}', got[0] == got[1] and len({x[0] for x in got[0][0]}) == 3)
	usual = ['peaks', *data.settings, '--fragments', 'a=0.bed,b=1.bed', '--call-peaks', 'x.np', *PEAK_OPTIONS]
	bloodmap(*usual, '--replicated-peaks', '--group-counts', 'x.tsv', '--chr-order', 'order.txt')
	peaks = spans(rows('x.np'))
	good = rows('x.tsv') == table_of(peaks, {'a': rows('0.bed'), 'b': rows('1.bed')}) and len({x[0] for x in peaks}) == 3
	check('another order of sequences: replicates', good, str(rows('x.tsv')[:5]))


def test_background_as_cells():
	"""The log says so if there are very many cells, unless they are filtered by their TSS enrichment."""
	write_rows('genes.bed', [[n, 5000, 5001, 'x', 0, '+'] for n in data.genome])
	names = [''.join(x) for x in itertools.islice(itertools.product('ACGT', repeat=8), 26000)]
	strict = ['--min-cell-tss', '0.1']
	for name, cells, more, seen in (('many', names, [], 1), ('few', names[:20000], [], 0), ('filtered', names, strict, 0)):
		lines = [[random.choice('ABC'), random.randrange(2900, 7100), x] for x in cells for _ in range(16)]
		write_rows('many.tsv', [[f'chr{n}', at, at + 60 + random.randrange(20), x, 1] for n, at, x in lines])
		p = bloodmap(
			'peaks', *data.settings, '--cell-qc', 'x.tsv', '--tss', 'genes.bed', '--fragments', 'many.tsv', '--keep-duplicates', *more
		)
		good = p.stderr.count('more cells than most libraries hold') == seen and f'Found {len(cells)} cells' in p.stderr
		check(f'background as cells: {name}', good, p.stderr)


def test_groups():
	listed, absent = random.sample(data.cells, 9), 'ACGT' * 4
	group = {c: ('one', 'two')[i % 2] for i, c in enumerate(listed)}
	write_rows('groups.tsv', [('barcode', 'cluster'), *((c + '-1', group[c]) for c in listed), [absent]])
	bloodmap(
		*data.mapping, *data.pair, *data.barcodes, '--cell-groups', 'groups.tsv', '--group-signal', 'g.fw', '--cell-signal', 'c.fw'
	)
	cells = cell_fragments()
	names, got = read_figwig('c.fw')
	check(
		'listed cells',
		names == [c + '-1' for c in listed] + [absent] and got == per_cell([[*x[:3], x[3] + '-1'] for x in cells], names),
	)
	names, got = read_figwig('g.fw')
	want = per_cell([[*x[:3], group[x[3]]] for x in cells if x[3] in group], ('one', 'two'))
	check('signal of groups', names == ['one', 'two'] and got == want, f'{len(got)} bases')


def test_highest_summit():
	"""A peak with a low summit before a high one: its counts are written at the high one."""
	line, one, two = data.genome['chrA'], [], []
	for at, count in ((100000, 60), (100300, 150)):
		for i in range(count):
			size = 1000 + len(one)
			one.append((f'r{len(one)}', line[at + i % 9 : at + i % 9 + 50], 'F' * 50))
			two.append((f'r{len(two)}', flip(line[at + size - 50 : at + size]), 'F' * 50))
	write_reads('1.fq', one)
	write_reads('2.fq', two)
	write_reads('c.fq', [(n, data.cells[0], 'F' * 16) for n, _, _ in one])
	bloodmap(
		*data.mapping, '-1', '1.fq', '-2', '2.fq', '-b', 'c.fq', *PEAK_OPTIONS, '--peak-merge-max-length', '400',
		'--call-summits', '--call-peaks', 'x.np', '--peak-matrix', 'm.fw', '--min-cell-fragments', '1',
	)
	peak = [x for x in rows('x.np') if int(x[1]) < 100100 < int(x[2])]
	high = max(peak, key=lambda x: float(x[6]))
	bases = [b for _, b in read_figwig('m.fw')[1] if int(high[1]) <= b < int(high[2])]
	check('a peak with two summits', len(peak) > 1 and high != peak[0], str(peak))
	check('counts at the highest summit', bases == [int(high[1]) + int(high[9])], f'{bases}, {high}')
