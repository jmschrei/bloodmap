"""Peaks that replicates agree on, against what a simple computation says."""

import gzip
import json
import random

from common import PEAK_OPTIONS, bloodmap, check, data, read_bytes, rows, spans, write_rows
from expected import simple_peaks

MIX = 11400714819323198485
WORD = (1 << 64) - 1


def is_first(i):
	"""Whether the fragment with number `i` of its file is in the first half."""
	h = i + 1
	for _ in range(2):
		h = h * MIX & WORD
		h ^= h >> 32
	return h >> 40 & 1 == 0


def halves(lines):
	return [[x for i, x in enumerate(lines) if is_first(i) == first] for first in (True, False)]


def peaks_of(*files):
	return simple_peaks([x for lines in files for x in lines], 710000, 0.01)


def shared(peaks, *others):
	"""The peaks that overlap by half of their length, or half of the other's, with a peak of each of the others."""

	def meets(p, q):
		both = min(p[2], q[2]) - max(p[1], q[1])
		return p[0] == q[0] and both > 0 and (2 * both >= p[2] - p[1] or 2 * both >= q[2] - q[1])

	return [p for p in peaks if all(any(meets(p, q) for q in other) for other in others)]


def draw(peaks):
	"""The lines of a fragment file: 1,500 fragments anywhere, and around each peak, a (sequence, base, number), so many more."""
	places = []
	for name in random.choices(list(data.genome), [len(s) for s in data.genome.values()], k=1500):
		places.append((name, random.randrange(1000, len(data.genome[name]) - 1000)))
	for name, middle, number in peaks:
		places += [(name, int(random.gauss(middle, 60))) for _ in range(number)]
	lines = [(name, at, at + random.randint(40, 400), 'N', 60, random.choice('+-'), 1) for name, at in places]
	order = {name: i for i, name in enumerate(data.genome)}
	return [[str(y) for y in x] for x in sorted(lines, key=lambda x: (order[x[0]], *x[1:3], x[5] == '-'))]


def test_replicates():
	common = [(name, at, number) for name in data.genome for at, number in ((9000, 12), (20000, 20), (31000, 40), (45000, 9))]
	one = draw([*common, ('chrA', 100000, 40), ('chrA', 120000, 15)])
	two = draw([*common, ('chrB', 100000, 40), ('chrB', 120060, 15), ('chrA', 120160, 15)])
	write_rows('1.bed', one)
	with gzip.open('2.bed.gz', 'wt') as f:
		f.writelines('\t'.join(x) + '\n' for x in two)
	options = ['peaks', '-x', data.index, '-t', '3', *PEAK_OPTIONS, '--replicated-peaks']
	bloodmap(*options, '--fragments', '1.bed,2.bed.gz', '--signal', 'x.fw', '--call-peaks', 'x.np', '--qc', 'x.json')
	pooled, parts = peaks_of(one, two), [halves(one), halves(two)]
	in_two = shared(pooled, peaks_of(one), peaks_of(two))
	in_halves = shared(pooled, *(peaks_of(parts[0][i], parts[1][i]) for i in (0, 1)))
	own = [len(shared(peaks_of(x), *map(peaks_of, part))) for x, part in zip((one, two), parts)]
	whole = json.loads(read_bytes('x.json'))
	q = whole['replicates']
	got = [q[k] for k in ('pooled_peaks', 'peaks_in_two_replicates', 'peaks_in_pooled_halves')]
	check('numbers of peaks', got == [len(pooled), len(in_two), len(in_halves)] and 5 < min(got[1:]) and max(got[1:]) < got[0], str(got))
	got = [(x['fragments'], x['peaks_in_both_halves']) for x in q['samples']]
	check('replicates by themselves', got == [(len(one), own[0]), (len(two), own[1])], f'{got} and {own}')
	want = in_two if len(in_two) >= len(in_halves) else in_halves
	check('peaks of replicates', spans(rows('x.np')) == want and whole['peaks'] == len(want))
	named = 'one=1.bed,two=2.bed.gz'
	bloodmap(*options, '--fragments', named, '--call-peaks', 'n.np', '--signal', 'n.fw', '--qc', 'n.json', '--group-counts', 'n.tsv')
	check('replicates with names', read_bytes('n.np') == read_bytes('x.np') and read_bytes('n.fw') == read_bytes('x.fw'))
	names = [x['name'] for x in json.loads(read_bytes('n.json'))['replicates']['samples']]
	check('their names', names == ['one', 'two'] and rows('n.tsv')[0] == ['peak', 'one', 'two'] and len(rows('n.tsv')) == len(want) + 1)
	bloodmap(*options, '--fragments', '1.bed', '--call-peaks', 'y.np')
	want = shared(peaks_of(one), *map(peaks_of, halves(one)))
	check('one replicate', spans(rows('y.np')) == want and want, f'{len(want)} peaks')


def test_same_peaks_as_when_mapping():
	"""Without a second replicate, the peaks before the comparison are those that the mapping run finds."""
	for shift in ('0,0', '4,-5'):
		options = ['-x', data.index, '-t', '3', '--call-summits', *PEAK_OPTIONS]
		bloodmap('map', *options, *data.pair, '-o', 'x.bed.gz', '--call-peaks', 'x.np', '--shift', shift)
		p = bloodmap('peaks', *options, '--replicated-peaks', '--fragments', 'x.bed.gz', '--qc', 'x.json')
		n = json.loads(read_bytes('x.json'))['replicates']['pooled_peaks']
		check(f'as many peaks as when mapping, shifted by {shift}', n == len(rows('x.np')) > 10, p.stderr[-300:])


def test_ends_of_sequences():
	"""Fragments that a shift moves over an end of their sequence are left out."""
	size = len(data.genome['chrA'])
	lines = [x for x in rows(data.bulk) if x[0] == 'chrA' and 10 < int(x[1]) and int(x[2]) < size - 10]
	odd = [['chrA', 0, 60, '.', 0, '+'], ['chrA', 3, 90, '.', 0, '+'], ['chrA', size - 80, size, '.', 0, '+']]
	odd = [[*x, 1] for x in odd]
	write_rows('with.bed', [*odd[:2], *lines, odd[2]])
	write_rows('without.bed', lines)
	write_rows('other.bed', lines[::2])
	for name in ('with', 'without'):
		run = ['peaks', *data.settings, *PEAK_OPTIONS, '--replicated-peaks', '--shift', '-4,5']
		p = bloodmap(*run, '--fragments', f'{name}.bed,other.bed', '--call-peaks', f'{name}.np')
		noted = 'Note: 3 fragments were left out, as --shift' in p.stderr
		check(f'note of fragments at the ends, {name}', noted == (name == 'with'), p.stderr[-300:])
	check('peaks without fragments at the ends', read_bytes('with.np') == read_bytes('without.np') and len(rows('with.np')) > 3)
