"""Runs on fragment files in place of reads, and peaks of groups of cells."""

import gzip
import json
import os
import random

from common import BARCODE, PEAK_OPTIONS, bloodmap, check, data, read_bytes, refused, rows, spans, stops, write_rows
from common import write_bytes
from expected import read_figwig

CELL_OUTPUTS = ['np', 'fw', 'cells.fw', 'tsv', 'm.fw']
UNKNOWN = ['reads', 'reads_with_unusable_barcode', 'mapped_reads', 'trimming', 'tss_enrichment_encode', 'encode_checks', 'settings']
"""What --qc cannot know from a fragment file, and what holds such figures."""


def outputs(name):
	"""Options for all outputs per cell."""
	options = [*PEAK_OPTIONS, '--call-peaks', f'{name}.np', '--signal', f'{name}.fw', '--cell-signal', f'{name}.cells.fw']
	options += ['--cell-qc', f'{name}.tsv', '--peak-matrix', f'{name}.m.fw', '--qc', f'{name}.json', '--min-cell-fragments', '100']
	return [*options, '--tss', 'tss.bed']


def test_files_of_reads():
	"""Files that ENCODE and bedtools write for reads are not taken for fragments without a word."""
	mates = [(x[0], int(x[1]), int(x[2])) for x in rows(data.bulk)]
	write_rows('pairs.bedpe', [(c, a, a + 50, c, b - 50, b, f'r{i}', 60, '+', '-') for i, (c, a, b) in enumerate(mates)])
	ends = [y for c, a, b in mates for y in ((c, a, a + 50, 'N', 1000, '+'), (c, max(0, b - 50), b, 'N', 1000, '-'))]
	write_rows('reads.tagAlign', ends)
	run = ['peaks', '-x', data.index, '--call-peaks', 'x.new', *PEAK_OPTIONS]
	refused('BEDPE', *run, '--fragments', 'pairs.bedpe', says='pairs of mates')
	for name, count in (('reads.tagAlign', 1), (data.bulk, 0)):
		p = bloodmap(*run, '--fragments', name)
		check(f'a note on single reads for {name[-14:]}', p.stderr.count('look like single reads') == count, p.stderr[-300:])


def same_outputs(a, b):
	"""The outputs of two runs that differ."""
	x, y = ({k: v for k, v in json.loads(read_bytes(n + '.json')).items() if k not in UNKNOWN} for n in (a, b))
	return [k for k in CELL_OUTPUTS if read_bytes(f'{a}.{k}') != read_bytes(f'{b}.{k}')] + (['json'] if x != y else [])


def with_copies():
	"""Reads of which some are there two or three times, and a file of start sites."""
	files = []
	again = [i for i in range(len(data.one)) for _ in range(1 + (i % 7 == 0) + (i % 14 == 0))]
	for path, reads in (('1.fq', data.one), ('2.fq', data.two), ('b.fq', data.codes)):
		with open(path, 'w') as f:
			f.writelines(f'@{reads[i][0]}\n{reads[i][1]}\n+\n{reads[i][2]}\n' for i in again)
		files.append(path)
	sites = [(name, at, at + 1, '.', 0, '+') for name in data.genome for at in range(9000, len(data.genome[name]) - 5000, 9000)]
	write_rows('tss.bed', sites)
	return ['-1', files[0], '-2', files[1]], ['-b', files[2]]


def test_same_as_mapping():
	"""All outputs are those of the run that wrote the fragments, however they are packed and in whatever order they are."""
	pair, barcodes = with_copies()
	bloodmap(*data.mapping, *pair, *barcodes, '-o', 'f.tsv.gz', *outputs('want'))
	lines = gzip.decompress(read_bytes('f.tsv.gz')).decode().splitlines(keepends=True)
	with gzip.open('plain.tsv.gz', 'wt') as f:
		f.writelines(lines)
	with open('text.tsv', 'w') as f:
		f.writelines(['# a comment\n', *random.sample(lines, len(lines))])
	with open('dos.tsv', 'w', newline='') as f:
		f.write(''.join(lines).replace('\n', '\r\n').rstrip())
	for i in range(3):
		with open(f'part{i}.tsv', 'w') as f:
			f.writelines(lines[i::3])
	cases = {'f.tsv.gz': 'BGZF', 'plain.tsv.gz': 'plain gzip', 'text.tsv': 'unsorted text', 'dos.tsv': 'no last line end, CR LF'}
	cases['part0.tsv,part1.tsv,part2.tsv'] = 'three files'
	for files, name in cases.items():
		for threads in '17':
			bloodmap('peaks', '-x', data.index, '-t', threads, '--fragments', files, *outputs('got'))
			check(f'fragments from {name}, {threads} threads', not same_outputs('got', 'want'), str(same_outputs('got', 'want')))
	q = json.loads(read_bytes('got.json'))
	check('what a file does not say is null', all(q[k] is None for k in UNKNOWN[:5]) and q['duplicates'] > 300)
	bloodmap(*data.mapping, *pair, '-o', 'f.bed', '--signal', 'want.fw', '--call-peaks', 'want.np', *PEAK_OPTIONS, '--qc', 'want.json')
	run = ['peaks', *data.settings, *PEAK_OPTIONS, '--fragments', 'f.bed']
	bloodmap(*run, '--signal', 'got.fw', '--call-peaks', 'got.np', '--qc', 'got.json')
	x, y = (json.loads(read_bytes(n)) for n in ('want.json', 'got.json'))
	same = read_bytes('want.fw') == read_bytes('got.fw') and read_bytes('want.np') == read_bytes('got.np')
	check('fragments without barcodes', same and all(x[k] == y[k] for k in x if k not in UNKNOWN))
	bloodmap(*data.mapping, *pair, '--shift', '4,-5', '-o', 'moved.bed', '--signal', 'x.fw', '--call-peaks', 'want.np', *PEAK_OPTIONS)
	bloodmap('peaks', *data.settings, *PEAK_OPTIONS, '--fragments', 'moved.bed', '--signal', 'y.fw', '--call-peaks', 'got.np')
	same = read_figwig('x.fw') == read_figwig('y.fw') and read_bytes('want.np') == read_bytes('got.np')
	check('ends that were moved are taken as they are', same)
	bloodmap('peaks', *data.settings, '--fragments', 'moved.bed', '--shift', '-4,5', '--signal', 'y.fw')
	bloodmap('peaks', *data.settings, '--fragments', 'f.bed', '--signal', 'x.fw')
	check('and can be moved back', read_figwig('x.fw')[1] == read_figwig('y.fw')[1])
	write_rows('order.txt', [['chrC'], ['chrA']])
	more = ['--chr-order', 'order.txt', '--signal']
	bloodmap(*data.mapping, *pair, '-o', 'f.bed', *more, 'want.fw')
	bloodmap('peaks', *data.settings, '--fragments', 'f.bed', *more, 'got.fw')
	check('another order of sequences', read_bytes('want.fw') == read_bytes('got.fw') and rows('f.bed')[0][0] == 'chrC')


def test_large_files():
	"""Files of several pieces, whose borders cut lines in two, give what one thread reads from a plain gzip file."""
	cells = [''.join(random.choices('ACGT', k=BARCODE)) + '-1' for _ in range(3000)]
	lines = []
	for _ in range(90000):
		name = random.choice(list(data.genome))
		at = random.randrange(100, len(data.genome[name]) - 1000)
		lines.append([name, at, at + random.randint(20, 700), random.choice(cells), random.randint(1, 3)])
	write_rows('x.tsv', lines)
	text = read_bytes('x.tsv')
	with gzip.open('x.tsv.gz', 'wb', compresslevel=1) as f:
		f.write(text)
	for path, out in (('x.tsv', 'a'), ('x.tsv.gz', 'b')):
		bloodmap('peaks', *data.settings, '--fragments', path, '--cell-qc', out, '--min-cell-fragments', '1', '--keep-duplicates')
	table = {x[0]: int(x[2]) for x in rows('a')[1:]}
	want = {}
	for x in lines:
		want[x[3]] = want.get(x[3], 0) + 1
	check('files of several pieces', len(text) > 3 << 20 and read_bytes('a') == read_bytes('b') and table == want)


def test_end_marker():
	"""BGZF files without the empty block at their end may lack fragments, so they are read with one note for all of them."""
	bloodmap(*data.mapping, *data.pair, '-o', 'x.bed.gz')
	whole = read_bytes('x.bed.gz')
	write_bytes('1.bed.gz', whole[:-28])
	write_bytes('2.bed.gz', whole[:-28])
	for files, count in (('x.bed.gz', 0), ('1.bed.gz', 1), ('1.bed.gz,2.bed.gz', 1)):
		p = bloodmap('peaks', *data.settings, '--fragments', files, '--signal', 'x.fw')
		noted = p.stderr.count('no end marker of BGZF in 1.bed.gz') == count and ('and 1 more' in p.stderr) == (',' in files)
		check(f'the end marker of {files}', noted, p.stderr)


def test_names_of_barcodes():
	"""Barcodes can have any length and form, and a final -1 matters neither in the file nor in the list."""
	names = {c: ''.join(random.choices('ACGT', k=40)) + f'_{i % 3}' for i, c in enumerate(data.cells)}
	lines = rows(data.by_cell)
	write_rows('long.tsv', [[*x[:3], names[x[3]], x[4]] for x in lines])
	write_rows('ten.tsv', [[*x[:3], x[3] + '-1', x[4]] for x in lines])
	some = sorted(data.cells)[:5]
	count = {c: sum(x[3] == c for x in lines) for c in data.cells}
	for path, called in (('long.tsv', names), ('ten.tsv', {c: c + '-1' for c in names})):
		bloodmap('peaks', *data.settings, '--fragments', path, '--cell-qc', 'x', '--min-cell-fragments', '1')
		want = sorted((called[c], str(n)) for c, n in count.items())
		check(f'barcodes of {path}', [(x[0], x[2]) for x in rows('x')[1:]] == want)
	write_rows('list.txt', [[c] for c in some])
	bloodmap('peaks', *data.settings, '--fragments', 'ten.tsv', '--cell-qc', 'x', '--cell-groups', 'list.txt')
	check('a list without -1', [(x[0], int(x[2])) for x in rows('x')[1:]] == [(c, count[c]) for c in some])


def test_odd_fragments():
	lines = rows(data.by_cell)
	run = ['peaks', *data.settings, '--call-peaks', 'x.np', '--fragments']
	write_rows('other.tsv', [*lines, ['chrZ', '10', '90', data.cells[0], '1'], ['chrA', '1', '9999999', data.cells[0], '1']])
	p = bloodmap(*run, 'other.tsv')
	noted = '1 fragments are on' in p.stderr and '1 fragments of other.tsv reach' in p.stderr
	check('unknown sequences and ends beyond one are noted', noted, p.stderr)
	write_rows('few.tsv', [x[:4] for x in lines])
	bloodmap('peaks', *data.settings, '--fragments', 'few.tsv', '--qc', 'x.json', '--cell-qc', 'x.tsv', '--min-cell-fragments', '1')
	q = json.loads(read_bytes('x.json'))
	check('no counts of copies', q['duplicates'] is None and q['fragments'] == len(lines) and rows('x.tsv')[1][3] == 'NA')
	write_rows('bad.tsv', [*lines[:50], ['chrA', '5', 'x', 'AC', '1']])
	write_rows('short.tsv', [*lines[:50], ['chrA', '5', '90']])
	write_rows('swapped.tsv', [*lines[:50], ['chrA', '90', '50', 'AC', '1']])
	write_rows('none.tsv', [])
	write_rows('strand.tsv', [[*x[:3], '0', '+'] for x in lines])
	write_rows('far.tsv', [['chrA', '5', '90000', 'AC', '1']])
	with open('cut.tsv.gz', 'wb') as f:
		f.write(gzip.compress(read_bytes(data.by_cell))[:-20000])
	cases = [
		('bad.tsv', 'not a line like the first'),
		('short.tsv', 'not a line like the first'),
		('swapped.tsv', 'not a line like the first'),
		('strand.tsv', 'fifth column'),
		('none.tsv', 'holds no fragments'),
		('far.tsv', 'is this a fragment file'),
		('cut.tsv.gz', 'damaged or truncated'),
		(data.reads1, 'is not a fragment file'),
		('absent.tsv', 'does not exist'),
		(f'{data.by_cell},{data.bulk}', 'different columns'),
		(f'{data.by_cell},{data.by_cell}', 'given twice'),
		('/dev/null', 'is not a file'),
	]
	for path, says in cases:
		refused(f'--fragments {os.path.basename(path)}', *run, path, says=says)
	refused('an output of fragments from fragments', *run, data.by_cell, '-o', 'y.bed', says='an option of bloodmap index and bloodmap map')
	refused('cells without barcodes', *run, data.bulk, '--cell-qc', 'y', says='--fragments with barcodes')
	refused('fragments without an output', 'peaks', *data.settings, '--fragments', data.by_cell, says='needs an output')
	write_rows('strange.tsv', [[f'x{i}', 100, 300, 'ACGT', 1] for i in range(5)])
	refused('fragments of another genome', *run, 'strange.tsv', '--qc', 'y', says='no fragment is on a sequence of the index')
	refused('an output in place of the fragments', *run, 'few.tsv', '--qc', 'few.tsv', says='the same file')


def union(files):
	"""The regions that peaks of any file cover."""
	order, out = list(data.genome), []
	for name, a, b in sorted((x for f in files for x in spans(rows(f))), key=lambda x: (order.index(x[0]), *x[1:])):
		if out and out[-1][0] == name and a <= out[-1][2]:
			out[-1][2] = max(out[-1][2], b)
		else:
			out.append([name, a, b])
	return [tuple(x) for x in out]


def test_peaks_of_groups():
	"""The peaks of a group are those of its fragments alone, and all outputs count in the joined ones."""
	groups = {c: ('B cells', 'T/NK', 'rest')[i % 3] for i, c in enumerate(data.cells[:-2])}
	write_rows('groups.tsv', groups.items())
	lines = rows(data.by_cell)
	run = ['peaks', *data.settings, *PEAK_OPTIONS]
	files = {'B cells': 'B_cells', 'T/NK': 'T_NK', 'rest': 'rest'}
	for more in ([], ['--call-summits']):
		options = [*run, *more, '--cell-groups', 'groups.tsv', '--group-peaks', 'peaks/', '--call-peaks', 'all.np', '--peak-matrix', 'm']
		bloodmap('map', *options[1:], *data.pair, *data.barcodes)
		same = []
		for group, name in files.items():
			write_rows('own.tsv', [x for x in lines if groups.get(x[3]) == group])
			bloodmap(*run, *more, '--fragments', 'own.tsv', '--call-peaks', 'own.np')
			same.append(read_bytes('own.np') == read_bytes(f'peaks/{name}.narrowPeak') and len(rows('own.np')) > 5)
		label = 'summits' if more else 'peaks'
		check(f'{label} of groups', all(same) and len(os.listdir('peaks')) == 3, str(same))
		joined, want = rows('all.np'), union([f'peaks/{x}.narrowPeak' for x in files.values()])
		check(f'joined {label}', spans(joined) == want and len(want) > 20, f'{len(joined)} and {len(want)}')
		named = {f'{g}_{x[3]}': x for g, f in files.items() for x in rows(f'peaks/{f}.narrowPeak')}
		inside = [int(x[1]) + int(x[9]) == int(named[x[3]][1]) + int(named[x[3]][9]) and x[6:8] == named[x[3]][6:8] for x in joined]
		check(f'joined {label} have the best summit', all(inside))
		features = gzip.decompress(read_bytes('m/features.tsv.gz')).decode().splitlines()
		check(f'counts in joined {label}', [x.split('\t')[0] for x in features] == [f'{a}:{b}-{c}' for a, b, c in want])
	bloodmap(*options, '--fragments', data.by_cell, '--group-peaks', 'again', '--call-peaks', 'again.np', '-t', '1')
	same = [read_bytes(f'again/{x}') == read_bytes(f'peaks/{x}') for x in os.listdir('peaks')]
	check('groups from a fragment file, one thread', all(same) and read_bytes('again.np') == read_bytes('all.np'))
	bloodmap(*run, '--fragments', data.by_cell, '--cell-groups', 'groups.tsv', '--outdir', 'out')
	want = ['cells.tsv', 'group_counts.tsv', 'group_peaks', 'group_signal.fw', 'peak_matrix']
	want += ['peaks.narrowPeak', 'qc.json', 'report.html', 'signal.fw']
	check('a folder for groups', sorted(os.listdir('out')) == want, str(os.listdir('out')))
	write_rows('list.txt', [[c] for c in data.cells])
	write_rows('alike.tsv', [[c, 'a/b' if i % 2 else 'a b'] for i, c in enumerate(data.cells)])
	run += ['--fragments', data.by_cell, '--group-peaks', 'new']
	for name, more, says in (
		('groups without a list', [], 'need --cell-groups'),
		('a list without groups', ['--cell-groups', 'list.txt'], 'second column'),
		('peaks of groups beside given ones', ['--cell-groups', 'groups.tsv', '--use-peaks', data.bulk, '--qc', 'q'], 'cannot go'),
	):
		refused(name, *run, *more, says=says)
	p = bloodmap(*run, '--cell-groups', 'alike.tsv', fails=True)
	check('groups with one file name', stops(p, 'change one'), p.stderr[-200:])
