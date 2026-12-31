"""Several samples in one run, counts in tiles and per sample, and the web page."""

import gzip
import os
import random
import re
from html.parser import HTMLParser

from common import PEAK_OPTIONS, READ, bloodmap, check, data, flip, places, read_bytes, refused, rows, spans, write_reads, write_rows
from expected import read_figwig


def matrix_of(folder):
	"""The counts of a matrix by feature and barcode, and the lines of its features."""
	matrix, names, features = (
		gzip.decompress(read_bytes(f'{folder}/{x}.gz')).decode().splitlines() for x in ('matrix.mtx', 'barcodes.tsv', 'features.tsv')
	)
	got = {}
	for line in matrix[3:]:
		feature, cell, n = map(int, line.split())
		got[features[feature - 1].split('\t')[0], names[cell - 1]] = n
	head = [int(x) for x in matrix[2].split()]
	check(f'size of {folder}', head == [len(features), len(names), len(got)] and len(matrix) == 3 + len(got), str(head))
	return got, features


def cuts_of(lines):
	"""Each cut of fragments: sequence, base and barcode."""
	for x in lines:
		yield x[0], int(x[1]), x[3]
		yield x[0], int(x[2]) - 1, x[3]


def test_tiles():
	lines = rows(data.by_cell)
	for size in (500, 300):
		run = ['--tile-matrix', 't', '--tile-size', size, '--min-cell-fragments', '1', '--mito', 'chrC']
		bloodmap(*data.mapping, *data.pair, *data.barcodes, *run)
		got, features = matrix_of('t')
		want = {}
		for name, at, cell in cuts_of(lines):
			if name == 'chrC':
				continue
			start = at // size * size
			key = f'{name}:{start}-{min(start + size, len(data.genome[name]))}', cell
			want[key] = want.get(key, 0) + 1
		check(f'counts in tiles of {size}', got == want and len(want) > 1000, f'{len(got)} and {len(want)}')
		tiles = [(n, a, min(a + size, len(s))) for n, s in data.genome.items() if n != 'chrC' for a in range(0, len(s), size)]
		named = [f'{n}:{a}-{b}\t{n}:{a}-{b}\tTiles\t{n}\t{a}\t{b}' for n, a, b in tiles]
		check(f'names of tiles of {size}', features == named)
	refused('tiles without cells', *data.mapping, *data.pair, '--tile-matrix', 'x', says='needs')


def table_of(peaks, samples):
	"""The cuts in each peak of each sample, as text."""
	out = [['peak', *samples]]
	cuts = [[(n, at) for n, at, _ in cuts_of(lines)] for lines in samples.values()]
	for name, a, b in peaks:
		out.append([f'{name}:{a}-{b}', *(str(sum(n == name and a <= at < b for n, at in x)) for x in cuts)])
	return out


def test_names_of_samples_that_begin_alike():
	"""Cells are told apart by their file, not by the name that is written before them."""
	lines = rows(data.by_cell)
	write_rows('1.tsv', [x for x in lines if x[3] in data.cells[:3]])
	write_rows('2.tsv', [x for x in lines if x[3] in data.cells[3:10]])
	more = ['--fragments', 'a=1.tsv,a_b=2.tsv', '--min-cell-fragments', '1', '--report', 'x.html']
	bloodmap('peaks', *data.settings, *PEAK_OPTIONS, *more)
	page = read_bytes('x.html').decode()
	cells = {x: int(n) for x, n in re.findall(r'<tr><td>(\w+)</td><td class="num">(\d+)</td><td class="num">', page)}
	check('cells of each sample', cells == {'All': 10, 'a': 3, 'a_b': 7}, str(cells))


def test_samples_with_barcodes():
	"""The same barcode in two samples is two cells, and duplicates are only removed within one."""
	lines = rows(data.by_cell)
	parts = {'one': lines[::2], 'two': [*lines[1::2], *lines[:200:2]]}
	order = {n: i for i, n in enumerate(data.genome)}
	parts['two'].sort(key=lambda x: (order[x[0]], int(x[1]), int(x[2])))
	for name, x in parts.items():
		write_rows(f'{name}.tsv', x)
	write_rows('two_a.tsv', parts['two'][:900])
	write_rows('two_b.tsv', parts['two'][900:])
	run = ['peaks', *data.settings, *PEAK_OPTIONS, '--min-cell-fragments', '1', '--fragments']
	bloodmap(*run, 'one=one.tsv,two=two_a.tsv,two=two_b.tsv', '--outdir', 'out', '--tile-matrix', 't')
	names = ['cells.tsv', 'peak_matrix', 'peaks.narrowPeak', 'qc.json', 'report.html']
	names += ['sample_counts.tsv', 'sample_peaks', 'sample_signal.fw', 'signal.fw']
	check('a folder for samples', sorted(os.listdir('out')) == names, str(sorted(os.listdir('out'))))
	named = [[*x[:3], f'{name}_{x[3]}', *x[4:]] for name, part in parts.items() for x in part]
	want = {}
	for x in named:
		want[x[3]] = want.get(x[3], 0) + 1
	cells = {x[0]: int(x[2]) for x in rows('out/cells.tsv')[1:]}
	check('fragments per cell of samples', cells == {k: n for k, n in want.items() if n >= 1} and len(cells) == 40)
	same = []
	for name in parts:
		bloodmap(*run, f'{name}.tsv', '--call-peaks', 'own.np')
		same.append(read_bytes('own.np') == read_bytes(f'out/sample_peaks/{name}.narrowPeak') and len(rows('own.np')) > 3)
	check('peaks of samples', all(same), str(same))
	peaks = spans(rows('out/peaks.narrowPeak'))
	check('counts of samples', rows('out/sample_counts.tsv') == table_of(peaks, parts) and len(peaks) > 5)
	tracks, signal = read_figwig('out/sample_signal.fw')
	cuts = {}
	for name, part in parts.items():
		for n, at, _ in cuts_of(part):
			row = cuts.setdefault((n, at), {})
			row[name] = row.get(name, 0) + 1
	check('signal of samples', tracks == list(parts) and signal == cuts)
	groups = {x[3]: 'B' if i % 3 else 'A' for i, x in enumerate(sorted(named, key=lambda x: x[3])[::50])}
	write_rows('groups.tsv', groups.items())
	more = ['--cell-groups', 'groups.tsv', '--group-counts', 'g.tsv', '--use-peaks', 'out/peaks.narrowPeak']
	bloodmap(*run, 'one=one.tsv,two=two.tsv', *more)
	of = {g: [x for x in named if groups.get(x[3]) == g] for g in 'AB'}
	check('groups of cells of samples', sorted(map(sorted, zip(*rows('g.tsv')))) == sorted(map(sorted, zip(*table_of(peaks, of)))))
	got = matrix_of('t')[0]
	check('cells of samples in tiles', {c for _, c in got} == set(want) and sum(got.values()) == 2 * len(named))


def test_samples_without_barcodes():
	lines = rows(data.bulk)
	parts = {'a': lines[::2], 'b': lines[1::2]}
	for name, x in parts.items():
		write_rows(f'{name}.bed', x)
	run = ['peaks', *data.settings, *PEAK_OPTIONS]
	bloodmap(*run, '--fragments', 'a=a.bed,b=b.bed', '--call-peaks', 'x.np', '--signal', 'x.fw', '--group-counts', 'x.tsv', '--qc', 'q')
	bloodmap(*run, '--fragments', data.bulk, '--call-peaks', 'y.np', '--signal', 'y.fw')
	check('all samples together', read_bytes('x.np') == read_bytes('y.np') and read_bytes('x.fw') == read_bytes('y.fw'))
	peaks = spans(rows('x.np'))
	check('counts of bulk samples', rows('x.tsv') == table_of(peaks, parts) and len(peaks) > 5)
	refused('cells of bulk samples', *run, '--fragments', 'a=a.bed,b=b.bed', '--cell-qc', 'x.new', says='barcodes')
	refused('counts of one library', *run, '--fragments', data.bulk, '--group-counts', 'x.new', says='need --cell-groups')


def test_long_barcodes():
	"""Barcodes of three pieces of eight bases, each with a list of its own or all with one, and one error in each piece."""
	pieces = [[''.join(random.choices('ACGT', k=8)) for _ in range(6)] for _ in range(3)]
	every = [a + b + c for a in pieces[0] for b in pieces[1] for c in pieces[2]]
	cells = random.sample(every, len(data.cells))
	of = dict(zip(data.cells, cells))
	reads = [(n, of[c], q + 'F' * 8) for n, c, q in data.codes]
	write_reads('b.fq', reads)
	names = ['-b', 'b.fq']
	write_rows('sites.bed', [('chrA', 5000, 5001, 'x', 0, '+')])
	out = ['--min-cell-fragments', '1', *PEAK_OPTIONS, '--tss', 'sites.bed', '--peak-matrix', 'm']
	out += ['--cell-qc', 'c.tsv', '--cell-signal', 's.fw', '--call-peaks', 'x.np']
	bloodmap(*data.mapping, *data.pair, *names, '-o', 'plain.tsv')
	bloodmap(*data.mapping, *data.pair, *names, '-o', 'x.tsv', *out)
	check('fragments with long barcodes', read_bytes('plain.tsv') == read_bytes('x.tsv'))
	short = [*data.mapping, *data.pair, *data.barcodes, '--min-cell-fragments', '1', *PEAK_OPTIONS, '--tss', 'sites.bed']
	bloodmap(*short, '--peak-matrix', 'n', '--cell-qc', 'd.tsv', '--call-peaks', 'y.np')
	check('peaks with long barcodes', read_bytes('x.np') == read_bytes('y.np') and len(rows('x.np')) > 5)
	check('cells with long barcodes', sorted(rows('c.tsv')[1:]) == sorted([of[x[0]], *x[1:]] for x in rows('d.tsv')[1:]))
	want = {(p, of[c]): n for (p, c), n in matrix_of('n')[0].items()}
	check('matrix with long barcodes', matrix_of('m')[0] == want and len(want) > 50)
	check('tracks with long barcodes', read_figwig('s.fw')[0] == sorted(cells))
	bloodmap('peaks', *data.settings, *PEAK_OPTIONS, '--fragments', 'x.tsv', '--min-cell-fragments', '1', '--peak-matrix', 'f')
	check('the same from the fragments', all(read_bytes(f'f/{x}') == read_bytes(f'm/{x}') for x in os.listdir('m')))
	wrong = []
	for i, (n, c, q) in enumerate(reads):
		for k in range(i % 4):
			at = 8 * k + random.randrange(8)
			c, q = c[:at] + random.choice([x for x in 'ACGT' if x != c[at]]) + c[at + 1 :], q[:at] + '#' + q[at + 1 :]
		wrong.append((n, c, q))
	write_reads('w.fq', wrong)
	for i, x in enumerate(pieces):
		write_rows(f'l{i}', [[y] for y in x])
	write_rows('all', [[y] for y in sorted({y for x in pieces for y in x})])
	write_rows('cells', [[c] for c in cells])
	for name, lists, least in (('a list per piece', 'l0,l1,l2', 0.97), ('one list for all pieces', 'all', 0.9)):
		run = [*data.mapping, *data.pair, '-b', 'w.fq', '--barcode-whitelist', lists]
		bloodmap(*run, '-o', 'y.tsv')
		got, want = places('y.tsv', 4), places('x.tsv', 4)
		check(f'errors with {name}', len(got & want) > least * len(want) and len(got - want) < 0.01 * len(want), str(len(got & want)))
	bloodmap(*data.mapping, *data.pair, '-b', 'b.fq', '--barcode-whitelist', 'cells', '-o', 'y.tsv')
	check('a list of whole long barcodes', read_bytes('y.tsv') == read_bytes('x.tsv'))
	write_reads('r.fq', [(n, flip(c), q[::-1]) for n, c, q in reads])
	p = bloodmap(*data.mapping, *data.pair, '-b', 'r.fq', '--barcode-whitelist', 'l0,l1,l2', '-o', 'y.tsv')
	check('reversed barcodes with lists of pieces', read_bytes('y.tsv') == read_bytes('x.tsv'), p.stderr)
	run = [*data.mapping, *data.pair, '-b', 'b.fq', '-o', 'x.new', '--barcode-whitelist']
	refused('too few lists', *run, 'l0,l1', says='24')


class Page(HTMLParser):
	"""Checks that all elements of a page are closed in order, and counts them."""

	def __init__(self):
		super().__init__()
		self.open, self.count, self.good = [], {}, True

	def handle_starttag(self, tag, attrs):
		self.count[tag] = self.count.get(tag, 0) + 1
		if tag != 'meta':
			self.open.append(tag)

	def handle_startendtag(self, tag, attrs):
		self.count[tag] = self.count.get(tag, 0) + 1

	def handle_endtag(self, tag):
		self.good = self.good and bool(self.open) and self.open.pop() == tag


def look_at(path):
	page = Page()
	text = read_bytes(path).decode()
	page.feed(text)
	numbers = [float(x) for points in re.findall(r' points="([^"]*)"', text) for x in re.split('[ ,]', points.strip())]
	inside = bool(numbers) and all(0 <= x <= 480 for x in numbers)
	return text, page.count, page.good and not page.open and inside and 'http' not in text


def test_saturation():
	"""A report on a thinned library foresees the fragments of the whole one, also where fragments differ in how often they are read."""
	picked = random.Random(3)
	places = sorted({(n, a, a + picked.randint(50, 500)) for n in data.genome for a in range(200, 59000, 9)})
	copies = [picked.gammavariate(1.5, 1.6) for _ in places]
	cell = [picked.randrange(12) for _ in places]
	found = {}
	for part in (1, 4):
		lines = []
		for (n, a, b), mean, c in zip(places, copies, cell):
			times = sum(picked.random() < mean * part / 4 / 64 for _ in range(64))
			if times:
				lines.append((n, a, b, data.cells[c], times))
		write_rows(f'{part}.tsv', lines)
		common = ['peaks', *data.settings, '--genome-size', '710000', '--min-cell-fragments', 100]
		bloodmap(*common, '--fragments', f'{part}.tsv', '--report', f'{part}.html')
		table = re.findall(r'<tr><td>(This run|\d times)[^<]*</td>' + r'<td class="num">([\d,.%]+)</td>' * 3, look_at(f'{part}.html')[0])
		found[part] = [[float(x.strip('%').replace(',', '')) for x in line[1:]] for line in table]
		check(f'the present depth, {part}', len(table) == 4 and found[part][0][0] == len(lines), str(table))
	early, late = found[1], found[4][0]
	foreseen = [(early[2][i] + early[3][i]) / 2 for i in range(3)]
	good = [abs(x / y - 1) < 0.05 for x, y in zip(foreseen, late)]
	check('four times the sequencing', all(good), f'{foreseen} {late}')
	bloodmap(*common, '--fragments', '1.tsv', '--keep-duplicates', '--report', 'x.html')
	check('no estimate where copies are not known', 'times, expected' not in look_at('x.html')[0])


def test_report():
	write_rows('sites.bed', [(n, a, a + 1, 'x', 0, '+') for n in data.genome for a in range(5000, 55000, 5000)])
	common = [*data.mapping, *PEAK_OPTIONS, '--tss', 'sites.bed']
	bloodmap(*common, *data.pair, *data.barcodes, '--report', 'x.html')
	text, count, good = look_at('x.html')
	check('a report on cells', good and count['svg'] == 4 and count['table'] == 2, str(count))
	check('its number of fragments', f'>{len(rows(data.by_cell)):,}<' in text)
	bloodmap(*common, *data.pair, '--report', 'x.html')
	check('a report on a bulk library', look_at('x.html')[2] and look_at('x.html')[1]['svg'] == 2)
	bloodmap(*common, *data.single, '--report', 'x.html')
	check('a report on single reads', look_at('x.html')[2] and 'Read lengths' in look_at('x.html')[0])
	run = ['peaks', *common[1:], '--fragments', f'a&b={data.by_cell},<i>={data.by_cell}.2', '--report', 'x.html']
	write_rows(f'{data.by_cell}.2', rows(data.by_cell)[::3])
	bloodmap(*run)
	text, count, good = look_at('x.html')
	check('a report on samples', good and 'a&amp;b' in text and '&lt;i&gt;' in text, str(count))
	for name in ('1.fq', '2.fq'):
		write_reads(name, [('r', 'ACGT' * (READ // 4), 'F' * (READ // 4 * 4))])
	bloodmap(*common, '-1', '1.fq', '-2', '2.fq', '--report', 'x.html')
	check('a report on nothing', 'http' not in read_bytes('x.html').decode() and b'</html>' in read_bytes('x.html'))
