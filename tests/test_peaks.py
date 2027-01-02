"""Peaks, against what a simple computation says."""

import json

from common import PEAK_OPTIONS, bloodmap, check, data, last_line, places, read_bytes, refused, rows, spans, stops, write_reads, write_rows
from expected import GENOME_SIZE, HOLES, P_VALUE, fragments, per_base, read_figwig, simple_peaks


def test_peaks():
	bloodmap(*data.mapping, *data.pair, '-o', 'x.bed', '--call-peaks', 'x.np', *PEAK_OPTIONS, '--signal', 'x.fw')
	check('fragments are the same with peaks', read_bytes('x.bed') == read_bytes(data.bulk))
	found, want = rows('x.np'), simple_peaks(fragments(), GENOME_SIZE, P_VALUE)
	check('peaks', spans(found) == want and len(want) > 10, f'{len(found)} and {len(want)}')
	check('summits lie in their peaks', all(len(x) == 10 and 0 <= int(x[9]) < int(x[2]) - int(x[1]) for x in found))
	for t in '17':
		bloodmap(
			'map',
			'-x', data.index,
			'-t',
			t,
			*data.pair,
			*data.barcodes,
			'--call-peaks',
			f'{t}.np',
			*PEAK_OPTIONS,
			'--signal',
			f's{t}.fw',
			'--peak-matrix',
			f'm{t}.fw',
			'--cell-signal',
			f'c{t}.fw',
			'--min-cell-fragments',
			'200',
		)
	same = all(
		read_bytes(a) == read_bytes(b) for a, b in (('1.np', '7.np'), ('s1.fw', 's7.fw'), ('m1.fw', 'm7.fw'), ('c1.fw', 'c7.fw'))
	)
	check('peaks without fragments, one and seven threads', same)


def test_choosing_peaks():
	write_rows('holes.bed', HOLES)
	common = [*data.mapping, *data.pair, *PEAK_OPTIONS]
	bloodmap(*common, '--call-peaks', 'x.np')
	every = rows('x.np')
	bloodmap(*common, '--call-peaks', 's.np', '--call-summits')
	top = rows('s.np')
	inside = all(0 <= int(x[9]) < int(x[2]) - int(x[1]) for x in top)
	check(
		'--call-summits',
		places('s.np') == places('x.np') and len(top) >= len(every) and inside,
		f'{len(top)} in {len(every)} peaks',
	)
	k = len(every) // 3
	bloodmap(*common, '--call-peaks', 'k.np', '--max-peaks', k)

	def best(lines):
		return sorted((float(x[7]) for x in lines), reverse=True)

	check('--max-peaks', best(rows('k.np')) == best(every)[:k] and k > 3, f'{k} of {len(every)}')


def test_mitochondria():
	"""The mitochondrial sequence makes a signal, but no peaks."""
	usual = [*data.mapping, *data.pair, '--call-peaks', 'x.np', *PEAK_OPTIONS, '-o', 'x.bed', '--signal', 'x.fw']
	bloodmap(*usual, '--mito', 'chrC')
	want = simple_peaks([x for x in fragments() if x[0] != 'chrC'], GENOME_SIZE, P_VALUE)
	check('no peaks on chrM', spans(rows('x.np')) == want and len(want) > 5, f'{len(want)} peaks')
	check(
		'chrM stays in the signal and the fragments',
		read_figwig('x.fw')[1] == per_base(fragments()) and read_bytes('x.bed') == read_bytes(data.bulk),
	)
	bloodmap(*usual, '--mito', 'none')
	check('peaks with --mito none', spans(rows('x.np')) == simple_peaks(fragments(), GENOME_SIZE, P_VALUE))
	check('--mito with an unknown name', 'chrQ' in bloodmap(*usual, '--mito', 'chrQ', fails=True).stderr)


def test_chloroplast():
	"""A chloroplast, here chrC by its name, is noted where its cuts count for peaks or quality figures."""
	note, advice = 'chrC has a name of the chloroplast', '--exclude chrA,chrC leaves'
	for more, count in (
		(['--call-peaks', 'x.np', *PEAK_OPTIONS], 1),
		(['--call-peaks', 'x.np', *PEAK_OPTIONS, '--exclude', 'chrC'], 0),
		(['--call-peaks', 'x.np', *PEAK_OPTIONS, '--exclude', 'chrA'], 1),
		(['--call-peaks', 'x.np', *PEAK_OPTIONS, '--mito', 'chrC'], 0),
		(['--signal', 'x.fw'], 0),
	):
		p = bloodmap(*data.mapping, *data.pair, '-o', 'x.bed', *more)
		check(f'a chloroplast with {" ".join(more)}', p.stderr.count(note) == count and (advice in p.stderr) == ('chrA' in more), p.stderr)


def test_names_of_chromosomes():
	"""Which sequences are taken for main chromosomes, and which for the mitochondrial one."""
	cases = [
		(('1', '2', 'MT'), {'1', '2'}, 'MT'),
		(('chrII', 'chr2L', 'MtDNA'), {'chrII', 'chr2L'}, 'MtDNA'),
		(('W', 'III', 'Mito'), {'W', 'III'}, 'Mito'),
		(('NC_000001.11', 'NW_003315905.1', 'NC_012920.1'), {'NC_000001.11'}, 'NC_012920.1'),
		(('chr1', 'chr1_KI270706v1_random', 'chrM'), {'chr1'}, 'chrM'),
	]
	for names, main, mito in cases:
		with open('named.fa', 'w') as f:
			f.write(''.join(f'>{n}\n{s}\n' for n, s in zip(names, data.genome.values())))
		bloodmap('index', '-r', 'named.fa', '-o', 'named.bloodmap')
		p = bloodmap(
			'map',
			'-x',
			'named.bloodmap',
			*data.pair,
			'-t',
			data.threads,
			'--exclude',
			'not-main',
			'--peak-pvalue',
			P_VALUE,
			'--genome-size',
			GENOME_SIZE,
			'--call-peaks',
			'x.np',
			'--qc',
			'x.json',
		)
		found = json.loads(read_bytes('x.json'))['settings']['mitochondrial_sequence']
		notes = (mito is None) == ('--mito can name it' in p.stderr)
		check(
			f'chromosomes named {", ".join(names)}',
			{x[0] for x in rows('x.np')} == main and found == mito and notes,
			p.stderr[:200],
		)
	refused('no main chromosome', *data.mapping, *data.pair, '--exclude', 'not-main', '--qc', 'q', says='named like a main')


def test_nothing_to_call():
	write_reads('none.fq', [])
	p = bloodmap(*data.mapping, '-1', 'none.fq', '-2', 'none.fq', '--call-peaks', 'x.np', '--signal', 'x.fw')
	check(
		'no reads, no peaks',
		rows('x.np') == [] and read_figwig('x.fw')[1] == {} and 'no cuts' in p.stderr and '18446744' not in p.stderr,
		p.stderr[-200:],
	)
	bloodmap(*data.mapping, *data.pair, *data.barcodes, '-o', 'c.bed', '--cell-qc', 'q.tsv', '--min-cell-fragments', '100000')
	check('a table without cells', [x[1] for x in rows('q.tsv')[1:]] == ['0'] * 20 and len(rows('c.bed')) > 3900)
	p = bloodmap(
		*data.mapping,
		*data.pair,
		*data.barcodes,
		'-o',
		'd.bed',
		'--cell-signal',
		's.fw',
		'--min-cell-fragments',
		'100000',
		fails=True,
	)
	check('a signal without cells', stops(p, 'nothing to write to s.fw') and len(rows('d.bed')) > 3900, last_line(p))


def test_width_of_cuts():
	"""--peak-extend sets the window whose cuts are compared with those nearby."""
	for width in (80, 301):
		bloodmap(*data.mapping, *data.pair, *PEAK_OPTIONS, '--peak-extend', width, '--call-peaks', 'x.np')
		want = simple_peaks(fragments(), GENOME_SIZE, P_VALUE, width=width)
		check(f'peaks with cuts of {width} bases', spans(rows('x.np')) == want and len(want) > 5, f'{len(rows("x.np"))} and {len(want)}')
