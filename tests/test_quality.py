"""Figures of quality, for the library and for each cell."""

import gzip
import json
import math
import os
import random

from common import PEAK_OPTIONS, bloodmap, check, data, flip, read_bytes, rows, write_reads, write_rows
from expected import cuts_of, hits, simple_peaks

HOLES = [('chrA', 50000, 90000), ('chrB', 100, 60000), ('chrB', 59000, 61000), ('chrB', 61000, 61001)]
COUNTS = ('fragments', 'duplicates', 'excluded_fragments', 'cuts', 'cuts_in_peaks', 'tss_cuts', 'tss_flank_cuts')
GENE = 900
CORE, FLANK, FLANK_START = 50, 2000, 1900
LEAST_FLANK_CUTS = 20
"""A cell's enrichment is computed as if it had at least so many cuts beside genes."""


def load(path):
	return json.loads(read_bytes(path))


def near(x, y):
	return x == y if None in (x, y) else abs(x - y) < 1e-4


def enrichment(core, flank):
	return core / (2 * CORE + 1) / (flank / (2 * (FLANK - FLANK_START)))


def write_annotation():
	"""Peaks, genes and holes, as files and as lists. The genes come back as the places of their starts."""
	genome = data.genome
	peaks = [(n, a, a + random.randint(200, 3000)) for n in genome for a in range(1000, len(genome[n]) - 4000, 9000)]
	genes = [(n, random.randrange(0, len(genome[n]) - GENE), random.choice('+-')) for n in genome for _ in range(25)]
	genes += genes[:3] + [('chrA', 0, '+')]
	write_rows('peaks.bed', peaks)
	write_rows('genes.bed', [(n, a, a + GENE, 'g', 0, s) for n, a, s in genes])
	write_rows('holes.bed', HOLES)
	return peaks, {(n, a if s == '+' else a + GENE - 1) for n, a, s in genes}


def write_with_duplicates():
	"""Every seventh pair three times and some twice. Returns their number."""
	again = [i for i in range(len(data.one)) for _ in range(3 if i % 7 == 0 else 2 if i % 11 == 0 else 1)]
	for name, reads in (('1.fq', data.one), ('2.fq', data.two), ('b.fq', data.codes)):
		write_reads(name, [(f'q{j}', *reads[i][1:]) for j, i in enumerate(again)])
	return len(again)


def near_genes(cuts, starts, least, most):
	return sum(n == m and least <= abs(i - t) <= most for n, i in cuts for m, t in starts)


def counts(lines, peaks, starts, holes=()):
	"""The figures named in COUNTS."""
	used = [x for x in lines if not hits(x, holes)]
	cuts = [(x[0], i) for x in used for i in cuts_of(x)]
	return [
		len(lines),
		sum(int(x[4]) - 1 for x in lines),
		len(lines) - len(used),
		len(cuts),
		sum(hits(x, peaks) for x in used),
		near_genes(cuts, starts, 0, CORE),
		near_genes(cuts, starts, FLANK_START + 1, FLANK),
	]


def test_library_and_cells():
	peaks, starts = write_annotation()
	pairs = write_with_duplicates()
	bloodmap(
		*data.mapping,
		'-1',
		'1.fq',
		'-2',
		'2.fq',
		'-b',
		'b.fq',
		'-o',
		'x.tsv',
		'--qc',
		'x.json',
		'--cell-qc',
		'x.cells',
		'--tss',
		'genes.bed',
		'--use-peaks',
		'peaks.bed',
		'--exclude',
		'holes.bed',
		'--min-cell-fragments',
		'1',
	)
	lines, q = rows('x.tsv'), load('x.json')
	want = counts(lines, peaks, starts, HOLES)
	check('counts', [q[k] for k in COUNTS] == want and want[1] > 1000, str(want))
	check('sites, reads and no chrM', q['tss'] == len(starts) and q['reads'] == 2 * pairs and q['mitochondrial_fraction'] is None)
	w = dict(zip(COUNTS, want))
	check(
		'ratios',
		near(q['duplicate_rate'], w['duplicates'] / (w['fragments'] + w['duplicates']))
		and near(q['fraction_in_peaks'], w['cuts_in_peaks'] / w['cuts'])
		and near(q['tss_enrichment'], enrichment(w['tss_cuts'], w['tss_flank_cuts'])),
	)
	sizes = [int(x[2]) - int(x[1]) for x in lines]
	check('fragment lengths', q['fragment_lengths'] == [sizes.count(i) for i in range(max(sizes) + 1)])
	head, *table = rows('x.cells')
	good = [x[0] for x in table] == sorted({x[3] for x in lines})
	for x in table:
		x = dict(zip(head, x))
		want = counts([y for y in lines if y[3] == x['barcode']], peaks, starts, HOLES)
		good &= [int(x[k]) for k in COUNTS] == want and x['mitochondrial_fragments'] == 'NA'
		found = None if x['tss_enrichment'] == 'NA' else float(x['tss_enrichment'])
		good &= near(found, enrichment(want[5], max(want[6], LEAST_FLANK_CUTS)))
	check('quality of cells', good, f'{len(table)} cells')


def test_fragments_of_cells():
	"""Nucleosomes, chrM and places with more than two fragments of a cell, here from few cells that share pieces of the genome."""
	first, second, codes = [], [], []
	for i in range(3000):
		name, at, size = random.choice(['chrA', 'chrC']), random.randrange(1000, 9000), random.choice([60, 100, 200, 290, 400])
		s = data.genome[name][at : at + size]
		first.append((f'r{i}', s[:50], 'F' * len(s[:50])))
		second.append((f'r{i}', flip(s)[:50], 'F' * len(s[:50])))
		codes.append((f'r{i}', data.cells[min(int(random.expovariate(0.5)), 9)], 'F' * 16))
	for path, reads in (('1.fq', first), ('2.fq', second), ('b.fq', codes)):
		write_reads(path, reads)
	options = ['--mito', 'chrC', '--min-cell-fragments', '1', '--cell-qc', 'x.cells', '-o', 'x.tsv']
	bloodmap(*data.mapping, '-1', '1.fq', '-2', '2.fq', '-b', 'b.fq', *options)
	lines, (head, *table) = rows('x.tsv'), rows('x.cells')
	crowded, good = {}, True
	for x in table:
		x = dict(zip(head, x))
		mine = [(y[0], int(y[1]), int(y[2])) for y in lines if y[3] == x['barcode']]
		sizes = [b - a for name, a, b in mine if name != 'chrC']
		free, mono = sum(n < 150 for n in sizes), sum(150 < n <= 300 for n in sizes)
		good &= near(float(x['nucleosome_signal']), mono / free)
		good &= near(float(x['mitochondrial_fraction']), 1 - len(sizes) / len(mine))
		depth = [0] * 10001
		for name, a, b in mine:
			if name == 'chrA':
				for i in range(a, b):
					depth[i] += 1
		crowded[x['barcode']] = sum(y > 2 >= x for x, y in zip(depth, depth[1:]))
		good &= crowded[x['barcode']] == int(x['crowded_places'])
	check('nucleosomes, chrM and crowded places', good and max(crowded.values()) > 15, str(crowded))
	places = {x[0]: int(x[head.index('crowded_places')]) for x in table}
	mean = sum(places.values()) / len(places)
	for x in table:
		n = places[x[0]]
		below = math.fsum(math.exp(k * math.log(mean) - mean - math.lgamma(k + 1)) for k in range(n))
		score, chance = float(x[head.index('multiplet_score')]), 1 - below
		good &= score == 0 if n < mean else chance < 1e-9 or abs(score + math.log10(chance)) < 0.01
	check('scores of multiplets', good, str(places))


def test_genes():
	"""Start sites come from the genes of a GTF or GFF3 file, those that code for proteins if there are any, or from transcripts."""
	genes = []
	for i in range(40):
		name = random.choice(list(data.genome))
		at = random.randrange(0, len(data.genome[name]) - GENE)
		genes.append((name, at, at + GENE, random.choice('+-'), 'protein_coding' if i % 2 else 'lncRNA'))

	def write(path, kind, text, some):
		with open(path, 'w') as f:
			f.write('##a comment\n')
			for name, a, b, strand, biotype in some:
				f.write('\t'.join((name, 'x', kind, str(a + 1), str(b), '.', strand, '.', text % biotype)) + '\n')
				f.write('\t'.join((name, 'x', 'exon', str(a + 9), str(b), '.', strand, '.', text % biotype)) + '\n')

	gtf = 'gene_id "g"; gene_type "%s";'
	coding = [x for x in genes if x[4] == 'protein_coding']
	write('coding.gtf', 'gene', gtf, genes)
	write('coding.gff3', 'gene', 'ID=g;biotype=%s', genes)
	write('other.gtf', 'gene', gtf, genes[::2])
	write('transcripts.gtf', 'transcript', gtf, genes)
	for path, want in (('coding.gtf', coding), ('coding.gff3', coding), ('other.gtf', genes[::2]), ('transcripts.gtf', genes)):
		write_rows('want.bed', [(n, a, b, '.', 0, s) for n, a, b, s, _ in want])
		for tss, out in ((path, 'x.json'), ('want.bed', 'y.json')):
			bloodmap(*data.mapping, *data.pair, '--qc', out, '--tss', tss)
		check(f'start sites of {path}', read_bytes('x.json') == read_bytes('y.json') and load('x.json')['tss_cuts'] > 0)


def read_matrix(folder):
	"""The names of the features and cells, and the counts by feature and cell."""
	matrix, cells, features = (
		gzip.decompress(read_bytes(f'{folder}/{x}')).decode().splitlines() for x in ('matrix.mtx.gz', 'barcodes.tsv.gz', 'features.tsv.gz')
	)
	counts = {(int(a) - 1, cells[int(b) - 1]): int(n) for a, b, n in map(str.split, matrix[3:])}
	return [x.split('\t') for x in features], cells, counts


def test_gene_matrix():
	"""Cuts in genes and the 2,000 bases before them, also where genes overlap or reach the ends of a sequence. None on chrM."""
	genes = [('chrA', 500, 3000, '+'), ('chrA', 399000, 399900, '-'), ('chrC', 100, 9000, '+')]
	for _ in range(60):
		name, size = random.choice(['chrA', 'chrB']), random.choice([300, 5000, 60000])
		at = random.randrange(0, len(data.genome[name]) - size)
		genes.append((name, at, at + size, random.choice('+-')))
	gtf, gff = 'gene_id "id%d"; gene_type "protein_coding"; gene_name "n%d";', 'ID=id%d;Name=n%d;biotype=protein_coding'
	for path, text in (('g.gtf', gtf), ('g.gff3', gff)):
		with open(path, 'w') as f:
			for i, (name, a, b, strand) in enumerate(genes):
				f.write('\t'.join((name, 'x', 'gene', str(a + 1), str(b), '.', strand, '.', text % (i, i))) + '\n')
	options = [*data.mapping, *data.pair, *data.barcodes, '--mito', 'chrC', '--min-cell-fragments', '1']
	bloodmap(*options, '--tss', 'g.gtf', '--gene-matrix', 'gtf')
	bloodmap(*options, '--tss', 'g.gff3', '--gene-matrix', 'gff3', '-t', '1')
	features, cells, got = read_matrix('gtf')
	cuts, want, places = {}, {}, {}
	for x in rows(data.by_cell):
		for at in (int(x[1]), int(x[2]) - 1):
			cuts.setdefault(x[0], []).append((at, x[3]))
	for i, (name, a, b, strand) in enumerate(genes):
		if name != 'chrC':
			places[f'id{i}'] = (name, max(a - 2000, 0), b) if strand == '+' else (name, a, min(b + 2000, len(data.genome[name])))
	for i, (gene, name, kind, seq, a, b) in enumerate(features):
		a, b = int(a), int(b)
		check_place = places.pop(gene, None)
		if check_place != (seq, a, b) or name != 'n' + gene[2:] or kind != 'Gene Activity':
			check(f'place of {gene}', False, f'{check_place}')
		for at, cell in cuts[seq]:
			if a <= at < b:
				want[i, cell] = want.get((i, cell), 0) + 1
	check('genes of the matrix', not places and cells == sorted(data.cells))
	check('counts in genes', got == want and len(want) > 500, f'{len(got)} and {len(want)}')
	check('GTF and GFF3, 1 thread', all(read_bytes('gtf/' + x) == read_bytes('gff3/' + x) for x in os.listdir('gtf')))


def test_least_enrichment():
	"""--min-cell-tss picks cells by the figure in the table."""
	write_annotation()
	options = [*data.mapping, *data.pair, *data.barcodes, '--tss', 'genes.bed', '--min-cell-fragments', '1']
	bloodmap(*options, '--cell-qc', 'all.tsv')
	head, *table = rows('all.tsv')
	rise = {x[0]: float(x[head.index('tss_enrichment')]) for x in table}
	limit = sorted(rise.values())[10]
	bloodmap(*options, '--cell-qc', 'x.tsv', '--peak-matrix', 'm', '--min-cell-tss', limit - 1e-4, *PEAK_OPTIONS)
	want = sorted(k for k, x in rise.items() if x >= limit)
	check('cells by enrichment', read_matrix('m')[1] == want and 0 < len(want) < 20, str(rise))
	check('enrichment in the table', [x[0] for x in rows('x.tsv')[1:] if x[1] == '1'] == want and len(rows('x.tsv')) == 21)


def test_single_reads():
	write_annotation()
	bloodmap(*data.mapping, *data.single, '--qc', 'x.json', '--use-peaks', 'peaks.bed')
	q = load('x.json')
	check(
		'quality of single reads',
		q['cuts'] == q['fragments'] > 3800 and sum(q['read_lengths']) == q['fragments'] and q['tss_enrichment'] is None,
	)


def test_figures_of_encode():
	peaks, _ = write_annotation()
	write_with_duplicates()
	bloodmap(
		*data.mapping,
		'-1',
		'1.fq',
		'-2',
		'2.fq',
		'-o',
		'x.bed',
		'--qc',
		'x.json',
		'--tss',
		'genes.bed',
		'--call-peaks',
		'x.np',
		*PEAK_OPTIONS,
		'--regions',
		'some=peaks.bed,other=holes.bed',
	)
	q, lines = load('x.json'), rows('x.bed')
	n = [int(x[6]) for x in lines]
	good = near(q['nrf'], len(n) / sum(n)) and near(q['pbc1'], n.count(1) / len(n)) and near(q['pbc2'], n.count(1) / n.count(2))
	check('library complexity', good, f'{q["nrf"]} {q["pbc1"]} {q["pbc2"]}')
	size = q['estimated_library_size']
	check('library size', abs(size * (1 - math.exp(-sum(n) / size)) - len(n)) < 1, f'{size} for {len(n)} of {sum(n)}')

	def share(regions):
		"""ENCODE counts the ends of the lines as they are in the file."""
		ends = [(x[0], int(p)) for x in lines for p in x[1:3]]
		return sum(any(c == n and a <= p < b for n, a, b in regions) for c, p in ends) / len(ends)

	check(
		'cuts in regions',
		near(q['regions']['some'], share(peaks)) and near(q['regions']['other'], share(HOLES)),
		str(q['regions']),
	)
	checks = q['encode_checks']
	check(
		'no verdicts for an unknown genome',
		q['encode_genome'] is None
		and all(x['verdict'] is None for x in checks.values())
		and checks['pbc2']['value'] == q['pbc2'],
	)


def test_mitochondria():
	"""The mitochondrial sequence counts for no share."""
	peaks, starts = write_annotation()
	usual = [*data.mapping, *data.pair, '--qc', 'x.json', '--tss', 'genes.bed']
	bloodmap(*usual, '--call-peaks', 'x.np', *PEAK_OPTIONS, '--regions', 'some=peaks.bed', '--mito', 'chrC')
	q, lines = load('x.json'), rows(data.bulk)
	nuclear = [x for x in lines if x[0] != 'chrC']
	starts = {x for x in starts if x[0] != 'chrC'}
	called = simple_peaks(nuclear, 710000, 0.01)
	want = dict(zip(COUNTS, counts(nuclear, called, starts)))
	check(
		'chrM counts for no share',
		[q[k] for k in COUNTS[3:]] == [want[k] for k in COUNTS[3:]] and q['tss'] == len(starts),
		f'{q["cuts"]} cuts',
	)
	check('chrM counts for no region', near(q['regions']['some'], sum(hits(x, peaks) for x in nuclear) / want['cuts']))
	check(
		'chrM is counted',
		q['mitochondrial_fragments'] == len(lines) - len(nuclear)
		and q['fragments'] == len(lines)
		and q['excluded_fragments'] == 0,
	)
	settings = {
		'shift': [0, 0],
		'read_length': 50,
		'mitochondrial_sequence': 'chrC',
		'peak_pvalue': 0.01,
		'peak_extend': 150,
		'genome_size': 710000,
	}
	check('settings beside the figures', q['settings'] == settings, str(q['settings']))
	bloodmap(*usual, '--use-peaks', 'peaks.bed', '--mito', 'none')
	check('--mito none counts all', load('x.json')['cuts'] == 2 * len(lines))
	bloodmap(
		*data.mapping,
		*data.pair,
		*data.barcodes,
		'--mito',
		'chrC',
		'--cell-qc',
		'x.cells',
		'--tss',
		'genes.bed',
		'--use-peaks',
		'peaks.bed',
		'--min-cell-fragments',
		'1',
	)
	head, *table = rows('x.cells')
	cells = [x for x in rows(data.by_cell) if x[0] != 'chrC']
	good = len(table) == len(data.cells)
	for x in table:
		x = dict(zip(head, x))
		want = counts([y for y in cells if y[3] == x['barcode']], peaks, starts)
		good &= [int(x[k]) for k in COUNTS[3:]] == want[3:]
	check('chrM counts for no share of a cell', good)


def test_read_length():
	"""It is that of the longest of the first reads, not of the first."""
	write_annotation()
	name, s, q = data.one[0]
	write_reads('1.fq', [(name, s[:35], q[:35]), *data.one[1:]])
	for form, more in (('packed reads', []), ('reads as text', ['--read-format', 'r2:0:45'])):
		bloodmap(*data.mapping, *more, '-1', '1.fq', '-2', data.reads2, '--qc', 'x.json', '--tss', 'genes.bed')
		check(f'read length after a short first read, {form}', load('x.json')['settings']['read_length'] == 50)
