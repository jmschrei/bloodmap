"""Barcodes: lists of known ones, their direction, correction, translation, cells, and those that cannot be used."""

import gzip
import json
import random

from common import BARCODE, bloodmap, check, check_found, data, flip, places, raw_run, read_bytes, rows, stops, write_reads, write_rows


def test_list():
	write_rows('list.txt', [[c] for c in data.cells[:10]])
	bloodmap(*data.mapping, *data.pair, *data.barcodes, '--barcode-whitelist', 'list.txt', '-o', 'x.bed')
	write_rows('named.txt', [[c + '-1'] for c in data.cells[:10]])
	bloodmap(*data.mapping, *data.pair, *data.barcodes, '--barcode-whitelist', 'named.txt', '-o', 'y.bed')
	check('a list with the -1 of Cell Ranger', read_bytes('x.bed') == read_bytes('y.bed'))
	check_found('known barcodes', places('x.bed', 4), {x[:4] for x in data.truth if x[3] in data.cells[:10]})


def test_correction():
	"""One wrong base of a poor quality is corrected; a barcode far from all others is dropped."""
	near = []
	for i, (name, code, q) in enumerate(data.codes):
		near.append((name, ('C' if code[0] != 'C' else 'G') + code[1:], '#' + q[1:]) if i % 10 == 0 else (name, code, q))
	near[1] = (near[1][0], 'A' * BARCODE, 'F' * BARCODE)
	write_reads('near.fq', near)
	write_rows('list.txt', [[c] for c in data.cells])
	write_rows('names.txt', [(f'cell{i}', c) for i, c in enumerate(data.cells)])
	bloodmap(
		*data.mapping,
		*data.pair,
		'-b',
		'near.fq',
		'--barcode-whitelist',
		'list.txt',
		'--barcode-translate',
		'names.txt',
		'-o',
		'x.bed',
	)
	want = {t[:3] + (f'cell{data.cells.index(t[3])}',) for i, t in enumerate(data.truth) if i != 1}
	check_found('correction and translation of barcodes', places('x.bed', 4), want)


def test_long_barcodes():
	"""Barcodes of more than 16 bases, of which pairs differ in the first base only."""
	write_reads('long.fq', [(n, 'AC'[i % 2] + c, 'F' + q) for i, (n, c, q) in enumerate(data.codes)])
	bloodmap(*data.mapping, *data.pair, '-b', 'long.fq', '-o', 'x.bed', '--cell-qc', 'x.tsv')
	want = {(*x[:3], 'AC'[i % 2] + x[3]) for i, x in enumerate(data.truth)}
	check_found('barcodes of 17 bases', places('x.bed', 4), want)
	check('their table', {x[0] for x in rows('x.tsv')[1:]} == {x + c for x in 'AC' for c in data.cells})


def test_barcodes_from_a_pipe():
	"""With a list, barcodes are read twice, which a pipe does not allow, wherever it stands among the files."""
	n = len(data.codes) // 2
	for name, reads in (('a', data.one), ('c', data.two), ('b', data.codes)):
		write_reads(f'{name}1.fq', reads[:n])
		write_reads(f'{name}2.fq', reads[n:])
	write_rows('list.txt', [[c] for c in data.cells])
	first, second = read_bytes('b1.fq'), read_bytes('b2.fq')
	for files, piped in (('/dev/stdin,b2.fq', first), ('b1.fq,/dev/stdin', second)):
		args = [*data.mapping, '-1', 'a1.fq,a2.fq', '-2', 'c1.fq,c2.fq', '-b', files, '-o', 'x.bed']
		p = raw_run(*args, input=piped)
		check(f'barcodes from {files}', p.returncode == 0 and read_bytes('x.bed') == read_bytes(data.by_cell), p.stderr.decode()[-300:])
		p = raw_run(*args, '--barcode-whitelist', 'list.txt', input=piped)
		check(f'{files} with a list', p.returncode == 1 and b'must come from files' in p.stderr, p.stderr.decode()[-300:])


def test_duplicates_across_cells():
	"""The same fragment in two cells is two fragments."""
	write_reads('1.fq', data.one * 2)
	write_reads('2.fq', data.two * 2)
	other = {c: data.cells[i - 1] for i, c in enumerate(data.cells)}
	write_reads('b.fq', data.codes + [(n, other[c], q) for n, c, q in data.codes])
	bloodmap(*data.mapping, '-1', '1.fq', '-2', '2.fq', '-b', 'b.fq', '-o', 'x.bed')
	once = rows(data.by_cell)
	want = {tuple(x) for x in once} | {(*x[:3], other[x[3]], x[4]) for x in once}
	got = {tuple(x) for x in rows('x.bed')}
	check('a fragment in two cells', got == want and len(got) == 2 * len(once), f'{len(got)} and {len(want)}')


def test_direction():
	"""Barcodes that match the list as reverse complements are turned round, and the qualities with them."""
	turned = [(n, flip(c), q[::-1]) for n, c, q in data.codes]
	for i in range(0, len(turned), 10):
		n, c, q = turned[i]
		turned[i] = (n, c[:-1] + ('A' if c[-1] != 'A' else 'C'), q[:-1] + '#')
	write_reads('turned.fq', turned)
	write_rows('list.txt', [[c] for c in data.cells])
	options = [*data.mapping, *data.pair, '-b', 'turned.fq', '--barcode-whitelist', 'list.txt']
	p = bloodmap(*options, '-o', 'x.bed')
	bloodmap(*options, '--read-format', 'bc:0:-1:-', '-o', 'y.bed')
	check('reverse complements are noticed', 'as reverse complements' in p.stderr and read_bytes('x.bed') == read_bytes(data.by_cell))
	check('reverse complements as asked for', read_bytes('x.bed') == read_bytes('y.bed'))
	write_rows('other.txt', [[''.join(random.choices('ACGT', k=BARCODE))] for _ in range(20)])
	p = bloodmap(*data.mapping, *data.pair, *data.barcodes, '--barcode-whitelist', 'other.txt', '-o', 'z.bed', fails=True)
	check('a list that fits neither way is refused', stops(p, 'less than 5%'), p.stderr[-200:])


def test_short_barcodes():
	"""Without a list, barcodes that were cut short are left out, also if the first one is, and never filled up."""
	whole = read_bytes(data.by_cell)
	for form in ('packed', 'text'):
		for i in (0, 50):
			cut = [(n, c[:10], q[:10]) if j == i else (n, c, q) for j, (n, c, q) in enumerate(data.codes)]
			write_reads('short.fq', cut, opener=gzip.open if form == 'text' else open)
			p = bloodmap(*data.mapping, *data.pair, '-b', 'short.fq', '-o', 'x.bed')
			lost = set(whole.split(b'\n')) ^ set(read_bytes('x.bed').split(b'\n'))
			check(f'barcode {i} cut short, {form}', len(lost) <= 2 and 'left out: 1.' in p.stderr, f'{len(lost)} {p.stderr[-300:]}')


def test_chemistry():
	"""The kits find barcodes behind a spacer or between linkers, in either direction with a list, and refuse reads that are too short."""
	write_rows('list.txt', [[c] for c in data.cells])
	linker = ''.join(random.choices('ACGT', k=30))

	def run(name, make, *more, fails=False):
		write_reads('made.fq', [(n, make(c), 'F' * len(make(c))) for n, c, _ in data.codes])
		return bloodmap(*data.mapping, *data.pair, '-b', 'made.fq', '-o', name, *more, fails=fails)

	for name, make, kit in (
		('10x-atac', lambda c: c, '10x-atac'),
		('10x-atac with more bases', lambda c: c + 'ACGT', '10x-atac'),
		('10x-multiome', lambda c: 'CAGACGCG' + c, '10x-multiome'),
		('10x-multiome without the spacer', lambda c: c, '10x-multiome'),
	):
		run('x.bed', make, '--chemistry', kit)
		check(name, read_bytes('x.bed') == read_bytes(data.by_cell))
		p = run('y.bed', lambda c, make=make: make(flip(c)), '--chemistry', kit, '--barcode-whitelist', 'list.txt')
		check(name + ', turned', read_bytes('y.bed') == read_bytes(data.by_cell) and 'as reverse complements' in p.stderr, p.stderr)
	run('x.bed', lambda c: linker[:15] + c[:8] + linker + c[8:] + linker + c[4:12], '--chemistry', 'share-seq')
	want = {(*x[:3], x[3] + x[3][4:12]) for x in rows(data.by_cell)}
	check('share-seq', {tuple(x[:4]) for x in rows('x.bed')} == want)
	for kit, part in (('10x-atac', 12), ('10x-multiome', 12), ('share-seq', 16)):
		p = run('x.new', lambda c, part=part: c[:part], '--chemistry', kit, fails=True)
		check(f'reads too short for {kit}', stops(p, 'too short for ' + kit), p.stderr[-200:])


def test_finding_cells():
	"""Cells are told from barcodes with few fragments. Where all have few, the usual limit holds."""
	stray = [''.join(random.choices('ACGT', k=BARCODE)) for _ in data.codes]
	write_reads('some.fq', [(n, stray[i] if i % 5 == 0 else c, q) for i, (n, c, q) in enumerate(data.codes)])
	write_reads('all.fq', [(n, c, q) for (n, _, q), c in zip(data.codes, stray)])
	p = bloodmap(*data.mapping, *data.pair, '-b', 'some.fq', '--cell-qc', 'x.tsv')
	found = [x[0] for x in rows('x.tsv')[1:] if x[1] == '1']
	check('cells are found', 'Found 20 cells' in p.stderr and found == sorted(data.cells), p.stderr[-300:])
	few = [(n, stray[0], q) if i % 200 == 0 else (n, c, q) for i, (n, c, q) in enumerate(data.codes)]
	write_reads('few.fq', few)
	bloodmap(*data.mapping, *data.pair, '-b', 'few.fq', '--cell-qc', 'x.tsv', '--min-cell-fragments', '50')
	head, *table = rows('x.tsv')
	table = {x[0]: dict(zip(head, x)) for x in table}
	others = [k for k, x in table.items() if x['is_cell'] == '0']
	check('other barcodes are listed', len(table) == 21 and others == [stray[0]], str(others))
	check('no score for them', [k for k, x in table.items() if x['multiplet_score'] == 'NA'] == [stray[0]])
	p = bloodmap(*data.mapping, *data.pair, '-b', 'all.fq', '--cell-signal', 'x.fw', fails=True)
	check('no cells', 'do not stand out' in p.stderr and 'no barcode has 1000 fragments' in p.stderr, p.stderr[-300:])


def test_unusable():
	"""Without a list, barcodes with an N or of one base alone say nothing sure about their cell."""
	odd = {i for i in range(len(data.codes)) if i % 9 == 0}
	mixed = []
	for i, (name, code, q) in enumerate(data.codes):
		if i in odd:
			code = 'ACGT'[i // 18 % 4] * BARCODE if i % 2 else code[: i % BARCODE] + 'N' + code[i % BARCODE + 1 :]
		mixed.append((name, code, q))
	write_reads('n.fq', mixed)
	for name, reads in (('1.fq', data.one), ('2.fq', data.two), ('b.fq', data.codes)):
		write_reads(name, [x for i, x in enumerate(reads) if i not in odd])
	cases = [
		('packed reads', []),
		('reads as text', ['--read-format', 'r1:0:45']),
		('parts of reads', ['--read-format', 'bc:0:-1:-']),
	]
	for name, more in cases:
		p = bloodmap(*data.mapping, *data.pair, '-b', 'n.fq', '-o', 'n.bed', '--qc', 'n.json', *more)
		bloodmap(*data.mapping, '-1', '1.fq', '-2', '2.fq', '-b', 'b.fq', '-o', 'x.bed', *more)
		check(f'unusable barcodes are left out, {name}', read_bytes('n.bed') == read_bytes('x.bed') and len(rows('n.bed')) > 3000)
		check(
			f'unusable barcodes are counted, {name}',
			f'that are short, have an N or are of one base alone, left out: {len(odd)}.' in p.stderr
			and json.loads(read_bytes('n.json'))['reads_with_unusable_barcode'] == 2 * len(odd),
			p.stderr[-300:],
		)
