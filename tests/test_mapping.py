"""Whether reads are placed where they come from, also in hard cases."""

import random
import subprocess

from common import (
	BARCODE,
	bloodmap,
	check,
	check_found,
	data,
	flip,
	places,
	read_bytes,
	rows,
	simulate_pairs,
	spans,
	write_genome,
	write_reads,
	write_rows,
)

ADAPTER = 'CTGTCTCTTATACACATCTCCGAGCCCACGAGACTAAGGCGAATCTCGTATGCCGTCTTCTGCTTG' + 'A' * 300


def true_places(columns=3):
	return {x[:columns] for x in data.truth}


def share_found(options, first, second, truth):
	"""Share of the true fragments that a run finds; 0 if the run fails."""
	write_reads('p1.fq', first)
	write_reads('p2.fq', second)
	if subprocess.run([data.binary, *options, '-1', 'p1.fq', '-2', 'p2.fq', '-o', 'p.bed'], capture_output=True).returncode:
		return 0
	want = {x[:3] for x in truth}
	return len(places('p.bed') & want) / len(want)


def test_pairs():
	bloodmap(*data.mapping, *data.pair, '-o', 'x.bed')
	check_found('pairs', places('x.bed'), true_places())
	bloodmap('map', '-x', data.index, '-t', '1', *data.pair, '-o', 'x1.bed')
	check('pairs, one thread', read_bytes('x1.bed') == read_bytes('x.bed'))
	bloodmap(*data.mapping, *data.pair, *data.barcodes, '-o', 'x.bed')
	check_found('cells', places('x.bed', 4), true_places(4))


def map_pairs(index, first, second, *more):
	"""Writes these pairs and maps them to `x.bed`."""
	write_reads('1.fq', first)
	write_reads('2.fq', second)
	bloodmap('map', '-x', index, '-t', data.threads, '-1', '1.fq', '-2', '2.fq', *more, '-o', 'x.bed')


def spoil(s, n):
	"""Puts `n` wrong bases in a read."""
	for p in random.sample(range(len(s)), n):
		s = s[:p] + random.choice([c for c in 'ACGT' if c != s[p]]) + s[p + 1 :]
	return s


def test_hard_pairs():
	"""What single seeds cannot settle: a mate in a sequence that the genome has twice, and mates that overlap or read into the
	adapter, each with errors."""
	line = ''.join(random.choices('ACGT', k=300000))
	line = line[:200000] + line[50000:70000] + line[200000:]
	write_genome('twice.fa', {'chrT': line})
	bloodmap('index', '-r', 'twice.fa', '-o', 'twice.bloodmap')
	for name, least in (('one mate in a repeat', 0.9), ('overlapping mates', 0.85)):
		one, two, want = [], [], set()
		for i in range(1500):
			if name == 'one mate in a repeat':
				size = random.randint(200, 500)
				at = random.choice((50000, 70000, 200000, 220000)) - random.randint(60, size - 60)
			else:
				size = random.randint(45, 180)
				at = random.choice((1000, 80000, 230000)) + random.randint(0, 40000)
			piece = line[at : at + size]
			ends = [spoil((x + ADAPTER)[:100], 2) for x in (piece, flip(piece))]
			random.shuffle(ends)
			one.append((f'q{i}', ends[0], 'F' * 100))
			two.append((f'q{i}', ends[1], 'F' * 100))
			want.add(('chrT', at, at + size))
		map_pairs('twice.bloodmap', one, two)
		check_found(name, places('x.bed'), want, least, 0.03)


def test_gaps():
	"""A mate of each pair has an insertion or deletion of up to 7 bases, which must not move the ends of the fragment."""
	line = ''.join(random.choices('ACGT', k=300000))
	write_genome('gaps.fa', {'chrG': line})
	bloodmap('index', '-r', 'gaps.fa', '-o', 'gaps.bloodmap')
	for change in ('insertions', 'deletions'):
		one, two, want = [], [], set()
		for i in range(1500):
			size, n, p = random.randint(220, 500), random.randint(1, 7), random.randint(15, 80)
			at = random.randint(100, len(line) - size - 100)
			piece = line[at : at + size]
			ends = [piece, flip(piece)]
			random.shuffle(ends)
			s = ends[0]
			s = s[:p] + (''.join(random.choices('ACGT', k=n)) + s[p:] if change == 'insertions' else s[p + n :])
			one.append((f'q{i}', s[:100], 'F' * 100))
			two.append((f'q{i}', ends[1][:100], 'F' * 100))
			want.add(('chrG', at, at + size))
		map_pairs('gaps.bloodmap', one, two)
		check_found(change, places('x.bed'), want, 0.97, 0.03)


def test_damaged_reads():
	"""What sequencers and trimming do to a mate must not cost its pair: a tail of G, a run of N, a bad 3' end, or few bases left."""
	line = ''.join(random.choices('ACGT', k=300000))
	write_genome('damaged.fa', {'chrD': line})
	damages = {
		'a tail of G': lambda s: (s[: random.randint(45, 90)] + 'G' * 100)[:100],
		'a run of N': lambda s: (lambda p: s[:p] + 'N' * 10 + s[p + 10 :])(random.randint(0, 90)),
		"a bad 3' end": lambda s: s[:60] + ''.join(random.choices('ACGT', k=40)),
		'few bases': lambda s: s[: random.randint(32, 39)],
	}
	bloodmap('index', '-r', 'damaged.fa', '-o', 'damaged.bloodmap')
	for name, damage in damages.items():
		one, two, want = [], [], set()
		for i in range(1000):
			size = random.randint(220, 500)
			at = random.randint(100, len(line) - size - 100)
			ends = [x[:100] for x in (line[at : at + size], flip(line[at : at + size]))]
			random.shuffle(ends)
			ends[0] = damage(ends[0])
			one.append((f'q{i}', ends[0], 'F' * len(ends[0])))
			two.append((f'q{i}', ends[1], 'F' * 100))
			want.add(('chrD', at, at + size))
		map_pairs('damaged.bloodmap', one, two)
		check_found(f'a mate with {name}', places('x.bed'), want, 0.97, 0.01)


def test_repeats_with_errors():
	"""Of pairs from copies of a repeat, read with errors, few may be placed at another copy, and many must still be placed."""
	family = ''.join(random.choices('ACGT', k=1500))
	line = ''
	for _ in range(150):
		copy = ''.join(random.choice('ACGT') if random.random() < 0.02 else c for c in family)
		line += copy + ''.join(random.choices('ACGT', k=300))
	write_genome('family.fa', {'chrF': line})
	bloodmap('index', '-r', 'family.fa', '-o', 'family.bloodmap')
	one, two, truth = [], [], {}
	for i in range(20000):
		size = random.randint(60, 400)
		at = random.randint(0, len(line) - size)
		ends = [x[:50] for x in (line[at : at + size], flip(line[at : at + size]))]
		random.shuffle(ends)
		ends = [''.join(random.choice('ACGT') if random.random() < 0.02 else c for c in x) for x in ends]
		code = ''.join('ACGT'[i >> 2 * j & 3] for j in range(16))
		one.append((code, ends[0], 'F' * len(ends[0])))
		two.append((code, ends[1], 'F' * len(ends[1])))
		truth[code] = (at, at + size)
	write_reads('b.fq', [(x[0], x[0], 'F' * 16) for x in one])
	map_pairs('family.bloodmap', one, two, '-b', 'b.fq')
	right = wrong = 0
	for _, start, end, code, *_ in rows('x.bed'):
		near = abs(int(start) - truth[code][0]) <= 10 and abs(int(end) - truth[code][1]) <= 10
		right, wrong = right + near, wrong + (not near)
	check('diverged repeats, read with errors', right >= 8000 and wrong <= 900, f'{right} of 20000 right, {wrong} wrong')


def single_places(path):
	"""Sequence, strand and 5' end of each single read."""
	return {(x[0], int(x[1]) if x[5] == '+' else int(x[2]), x[5]) for x in rows(path)}


def test_single_reads():
	want = {(n, a, '+') if forward else (n, b, '-') for n, a, b, _, forward in data.truth}
	for t in '17':
		bloodmap('map', '-x', data.index, '-t', t, *data.single, '-o', f'x{t}.bed')
	check_found('single reads', single_places('x7.bed'), want, 0.96)
	starts = [(x[0], int(x[1])) for x in rows('x7.bed')]
	check('single reads in order', starts == sorted(starts))
	check('single reads, one thread', read_bytes('x1.bed') == read_bytes('x7.bed'))
	for length, errors, least in ((30, 0, 0.6), (36, 0, 0.99), (50, 1, 0.85), (75, 3, 0.85), (150, 6, 0.9), (300, 6, 0.95)):
		first, _, truth = simulate_pairs(data.genome, 2000, (320, 400), (length, 1))
		write_reads('1.fq', [(n, spoil(s, errors), q) for n, s, q in first])
		bloodmap(*data.mapping, '-1', '1.fq', '-o', 'x.bed')
		want = {(n, a, '+') if forward else (n, b, '-') for n, a, b, forward in truth}
		check_found(f'single reads of {length} bases with {errors} errors', single_places('x.bed'), want, least)
		check(f'length of single reads of {length} bases', {int(x[2]) - int(x[1]) for x in rows('x.bed')} == {length})


def test_raw_fragments():
	"""--keep-duplicates leaves copies as they are, and --shift moves the ends."""
	twice = ['-1', f'{data.reads1},{data.reads1}', '-2', f'{data.reads2},{data.reads2}']
	bloodmap(*data.mapping, *twice, '-o', 'x.bed')
	check('copies are removed', spans(rows('x.bed')) == spans(rows(data.bulk)))
	bloodmap(*data.mapping, *twice, '--keep-duplicates', '--shift', '4,-5', '-o', 'x.bed')
	got = spans(rows('x.bed'))
	check('moved ends', {(n, a - 4, b + 5) for n, a, b in got} == places(data.bulk), str(got[:2]))
	check('kept copies', len(got) >= 2 * len(rows(data.bulk)) and all(got.count(x) % 2 == 0 for x in got[:200]), str(len(got)))


def test_single_reads_with_barcodes():
	"""Barcodes and duplicates of single reads agree with those of their file given twice."""
	write_rows('list.txt', [[c] for c in data.cells[:10]])
	bloodmap(*data.mapping, *data.single, *data.barcodes, '-o', 'one.bed')
	bloodmap(
		*data.mapping, '-1', f'{data.reads1},{data.reads1}', '-b', f'{data.reads_b},{data.reads_b}',
		'-o', 'two.bed',
	)
	one, two = rows('one.bed'), rows('two.bed')
	check('duplicates of single reads', [x[:4] for x in one] == [x[:4] for x in two] and all(int(x[4]) > 1 for x in two))
	bloodmap(*data.mapping, *data.single, *data.barcodes, '--barcode-whitelist', 'list.txt', '-o', 'x.bed')
	check('known barcodes of single reads', {x[3] for x in rows('x.bed')} == set(data.cells[:10]))


def test_duplicates_of_single_reads():
	"""Reads on both strands that begin at the same leftmost base are no duplicates; those of one strand are, at any length."""
	at, line = 1000, data.genome['chrA']
	ends = [(line[at : at + n], flip(line[at : at + n])) for n in (50, 60)]
	reads = [ends[0][0], ends[1][0], ends[0][1], ends[0][0], ends[1][1], ends[0][1], ends[0][1]]
	write_reads('1.fq', [(f'r{i}', s, 'F' * len(s)) for i, s in enumerate(reads)])
	write_reads('c.fq', [(f'r{i}', data.cells[i % 2], 'F' * 16) for i in range(len(reads))])
	bloodmap(*data.mapping, '-1', '1.fq', '-o', 'x.bed')
	got = sorted((x[5], int(x[6])) for x in rows('x.bed'))
	check('duplicates of single reads by strand', got == [('+', 3), ('-', 4)], str(got))
	bloodmap(*data.mapping, '-1', '1.fq', '-b', 'c.fq', '-o', 'x.bed')
	got = sorted(int(x[4]) for x in rows('x.bed'))
	check('duplicates of single reads by strand and cell', got == [1, 1, 2, 3], str(got))


def test_single_reads_with_gaps():
	"""The 5' end stays where it is if a read has an insertion or deletion."""
	first, _, truth = simulate_pairs(data.genome, 2000, (320, 400), (110, 1))
	reads = []
	for i, (name, s, _) in enumerate(first):
		p, n = random.randint(20, 80), random.randint(1, 7)
		s = (s[:p] + s[p + n :] if i % 2 else s[:p] + ''.join(random.choices('ACGT', k=n)) + s[p:])[:100]
		reads.append((name, s, 'F' * 100))
	write_reads('1.fq', reads)
	bloodmap(*data.mapping, '-1', '1.fq', '-o', 'x.bed')
	want = {(n, a, '+') if forward else (n, b, '-') for n, a, b, forward in truth}
	check_found('single reads with gaps', single_places('x.bed'), want, 0.95)


def test_single_reads_in_repeats():
	"""A read from a sequence that the genome has twice has no place; one that reaches out of it has."""
	line = ''.join(random.choices('ACGT', k=100000))
	line = line[:70000] + line[20000:30000] + line[70000:]
	write_genome('twice.fa', {'chrT': line})
	bloodmap('index', '-r', 'twice.fa', '-o', 'twice.bloodmap')
	for name, low, high in (('inside', 20000, 29900), ('across the border', 19920, 19980)):
		starts = random.sample(range(low, high), 50)
		write_reads('1.fq', [(f'r{x}', line[x : x + 100], 'F' * 100) for x in starts])
		bloodmap('map', '-x', 'twice.bloodmap', '-1', '1.fq', '-o', 'x.bed')
		want = {('chrT', x, '+') for x in starts} if name != 'inside' else set()
		check(f'single reads of a repeat, {name}', single_places('x.bed') == want, str(len(rows('x.bed'))))


def test_lengths_of_reads():
	shares = [
		share_found(data.mapping, *simulate_pairs(data.genome, 2000, (45, 300), x, ADAPTER))
		for x in ((101, 40), (40, 101), (75, 50))
	]
	check('mates of unequal length', min(shares) > 0.97, str(shares))
	shares = [
		share_found(data.mapping, *simulate_pairs(data.genome, 2000, (45, 300), (n, n), ADAPTER)) for n in (240, 241, 251, 300)
	]
	check('adapters of reads over 240 bases', min(shares) > 0.97, str(shares))


def test_shortest_reads():
	"""Reads below --min-read-length are left out, also if the other mate is long enough."""
	for lengths in ((29, 29), (29, 60), (60, 29)):
		reads = simulate_pairs(data.genome, 1000, (70, 300), lengths)
		usual = share_found(data.mapping, *reads)
		lower = share_found([*data.mapping, '--min-read-length', '25'], *reads)
		check(f'reads of {lengths[0]} and {lengths[1]} bases', usual == 0 and lower > 0.95, f'{usual} {lower}')


def test_number_of_short_reads():
	"""Reads that are too short are counted, and do not make the index look wrong."""
	for i, size in (('1', 29), ('2', 60)):
		write_reads(f'{i}.fq', [(n, s[:size], q[:size]) for n, s, q in (data.one, data.two)[int(i) - 1]])
	n = len(data.one)
	with open('tail.fq', 'w') as f:
		for i, (_, s, _) in enumerate(data.one):
			f.write(f'@{i}\n{s[: 20 if i % 4 else 50] + "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC":.50}\n+\n{"F" * 50}\n')
	note = 'Number of reads left out as '
	bars = [''.join(random.choices('ACGT', k=BARCODE - 1)) for _ in data.one]
	write_reads('bars.fq', [(x[0], bars[i] + ('A' if i % 4 else 'N'), 'F' * BARCODE) for i, x in enumerate(data.one)])
	both, one = 'they or their mates have fewer than', 'they have fewer than'
	for name, args, text, count in (
		('pairs', ['-1', '1.fq', '-2', '2.fq'], f'{both} 30 bases', 2 * n),
		('parts of pairs', ['-1', data.reads1, '-2', data.reads2, '--read-format', 'r1:0:28'], f'{both} 30 bases', 2 * n),
		('unusable barcodes', ['-1', '1.fq', '-2', '2.fq', '-b', 'bars.fq'], f'{both} 30 bases', 2 * (n - -(-n // 4))),
		('single reads', ['-1', '1.fq'], f'{one} 30 bases', n),
		('a limit that is too low', ['-1', '1.fq', '--read-format', 'r1:0:20', '--min-read-length', '10'], f'{one} 24 bases', n),
		('trimmed reads', ['-1', 'tail.fq'], f'{one} 30 bases after trimming', n - -(-n // 4)),
		('no short reads', data.pair, '', 0),
		('a lower limit', ['-1', '1.fq', '-2', '2.fq', '--min-read-length', '25'], '', 0),
	):
		p = bloodmap(*data.mapping, *args, '-o', 'x.bed')
		good = f'{note}{text}: {count}.' in p.stderr if count else note not in p.stderr
		check(f'number of short reads: {name}', good and 'Is the index' not in p.stderr, p.stderr)


def test_shortest_parts_of_reads():
	"""The least length holds for the part of a read that is used, and is itself long enough."""
	for part, low, high in (('r1:0:29,r2:0:29', 0.95, 1), ('r1:0:28', 0, 0), ('r2:0:28', 0, 0)):
		share = share_found([*data.mapping, '--read-format', part], data.one, data.two, data.truth)
		check(f'parts {part}', low <= share <= high, str(share))


def test_longest_fragments():
	"""Fragments up to the limit of -l, around the 2048 bases from which they are kept in another form."""
	for limit in (2047, 2048):
		one, two, truth = simulate_pairs(data.genome, 1000, (limit - 3, limit + 3))
		write_reads('b.fq', [(n, data.cells[i % 20], 'F' * 16) for i, (n, _, _) in enumerate(one)])
		share_found([*data.mapping, '-l', str(limit), '-b', 'b.fq'], one, two, truth)
		found = {int(x[2]) - int(x[1]) for x in rows('p.bed')}
		want = {x[:3] for x in truth if int(x[2]) - int(x[1]) <= limit}
		check(f'fragments up to {limit} bases', len(places('p.bed') & want) > 0.95 * len(want) > 0 and max(found) == limit, str(found))


def test_ends_of_sequences():
	"""Single reads up to the first and the last bases of a sequence, which a shift does not move beyond its ends."""
	line, reads = data.genome['chrC'], []
	n = len(line)
	for at in (0, 7, 8, n - 58, n - 57, n - 50):
		for s in (line[at : at + 50], flip(line[at : at + 50])):
			reads.append((f'r{len(reads)}', s, 'F' * 50))
	write_reads('1.fq', reads)
	bloodmap(*data.mapping, '-1', '1.fq', '-o', 'x.bed')
	want = sorted(('chrC', str(a), str(a + 50), x) for a in (0, 7, 8, n - 58, n - 57, n - 50) for x in '+-')
	check('reads at the ends of a sequence', sorted((*x[:3], x[5]) for x in rows('x.bed')) == want, str(rows('x.bed')))
	p = bloodmap(*data.mapping, '-1', '1.fq', '--shift', '-7,8', '-o', 'x.bed')
	want = sorted(('chrC', str(int(a) - 7), b, x) if x == '+' else ('chrC', a, str(int(b) + 8), x) for _, a, b, x in want)
	want = [x for x in want if int(x[1]) >= 0 and int(x[2]) <= n]
	got = sorted((*x[:3], x[5]) for x in rows('x.bed'))
	check('and moved', got == want and len(got) == 9 and 'Note: 3 fragments were left out, as --shift' in p.stderr, str(got))


def test_pairs_at_ends_of_sequences():
	"""Pairs up to the ends, and those whose second best place is there: a copy at an end is no less a copy."""
	line = ''.join(random.choices('ACGT', k=6000))
	copy = line[2000:2200]
	write_genome('ends.fa', {'a': line, 'b': copy + ''.join(random.choices('ACGT', k=3000)) + line[4000:4200]})
	bloodmap('index', '-r', 'ends.fa', '-o', 'ends.bloodmap')
	places_ = [(0, 200), (3, 250), (5800, 6000), (5799, 5996), (2000, 2200), (4000, 4200), (4001, 4199)]
	one = [(f'r{i}', line[a:b][:50], 'F' * 50) for i, (a, b) in enumerate(places_)]
	two = [(f'r{i}', flip(line[a:b])[:50], 'F' * 50) for i, (a, b) in enumerate(places_)]
	write_reads('1.fq', one)
	write_reads('2.fq', two)
	bloodmap('map', '-x', 'ends.bloodmap', '-1', '1.fq', '-2', '2.fq', '-o', 'x.bed')
	want = {('a', str(a), str(b)) for a, b in places_[:4]}
	check('pairs at the ends of a sequence, and none of two copies', {tuple(x[:3]) for x in rows('x.bed')} == want, str(rows('x.bed')))


def test_wrong_genome():
	"""A run on another genome, or with a mate the wrong way round, says that hardly anything maps."""
	write_genome('other.fa', {'a': ''.join(random.choices('ACGT', k=100000))})
	bloodmap('index', '-r', 'other.fa', '-o', 'other.bloodmap')
	write_reads('turned.fq', [(n, flip(s), q[::-1]) for n, s, q in data.two])
	for name, args in (
		('another genome', ['map', '-x', 'other.bloodmap', *data.pair]),
		('turned mates', [*data.mapping, '-1', data.reads1, '-2', 'turned.fq']),
	):
		p = bloodmap(*args, '-o', 'x.bed')
		check(f'{name} is noted', 'of the reads were mapped. Is the index of the right genome' in p.stderr, p.stderr)
	p = bloodmap(*data.mapping, *data.pair, '-o', 'x.bed')
	check('no such note else', 'Is the index' not in p.stderr, p.stderr)


def test_printed_numbers():
	"""The numbers of reads and of mapped ones, with some that come from nowhere."""
	odd = [(f'odd{i}', ''.join(random.choices('ACGT', k=50)), 'F' * 50) for i in range(5)]
	write_reads('1.fq', data.one[:100] + odd)
	write_reads('2.fq', data.two[:100] + odd)
	for args, mates in ((['-1', '1.fq', '-2', '2.fq'], 2), (['-1', '1.fq'], 1)):
		p = bloodmap(*data.mapping, *args, '-o', 'x.bed')
		want = f'Number of reads: {105 * mates}.\nNumber of mapped reads: {len(rows("x.bed")) * mates}.\n'
		check(f'printed numbers of {mates} mates', want in p.stderr and 90 < len(rows('x.bed')) <= 100, p.stderr)


def test_error_limits():
	first, second, truth = simulate_pairs(data.genome, 2000, (60, 400))
	shares = [share_found([*data.mapping, '-e', str(e)], first, second, truth) for e in range(16)]
	check('every limit of errors finds reads without errors', min(shares) > 0.97, str(shares))
	worse = [(n, s[:20] + 'CGTA'['ACGT'.index(s[20])] + s[21:], q) for n, s, q in first]
	share = share_found([*data.mapping, '-e', '0'], worse, second, truth)
	check('no errors allowed', share < 0.02, str(share))
	write_reads('1.fq', worse)
	bloodmap(*data.mapping, '-e', '0', '-1', '1.fq', '-o', 'x.bed')
	check('no errors allowed in single reads', len(rows('x.bed')) < 40, str(len(rows('x.bed'))))


def test_adapters_of_single_reads():
	"""Reads that are cut must map like reads that never had an adapter."""
	import json

	raw, clean = [], []
	for i in range(3000):
		name = random.choice(list(data.genome))
		size = random.randint(40, 120)
		at = random.randint(100, len(data.genome[name]) - 300)
		s = data.genome[name][at : at + size]
		if i % 2:
			s = flip(s)
		raw.append((f's{i}', (s + ADAPTER.rstrip('A') + 'G' * 100)[:100], 'I' * 100))
		clean.append((f's{i}', s[:100], 'I' * min(size, 100)))
	write_reads('raw.fq', raw)
	write_reads('clean.fq', clean)
	for name, reads, adapter in (('raw', 'raw', ''), ('named', 'raw', 'CTGTCTCTTATA'), ('clean', 'clean', ''), ('left', 'raw', 'none')):
		more = ['--adapter', adapter] if adapter else []
		bloodmap(*data.mapping, '-1', reads + '.fq', *more, '-o', name + '.bed', '--qc', name + '.json')
	got, named, want = ({(*x[:3], x[5]) for x in rows(name + '.bed')} for name in ('raw', 'named', 'clean'))
	check(
		'adapters of single reads',
		len(got & want) > 0.97 * len(want) > 2700 and got == named,
		f'{len(got & want)} of {len(want)}',
	)
	check('--adapter none', len(rows('left.bed')) < 0.95 * len(rows('raw.bed')), str(len(rows('left.bed'))))
	before, after = (json.loads(read_bytes(name + '.json'))['trimming'][0] for name in ('raw', 'clean'))
	share = sum('CTGTCTCTTATA' in x[1] for x in raw) / len(raw)
	check(
		'state of trimming',
		before['state'] == 'untrimmed'
		and before['adapter'] == 'nextera'
		and abs(before['adapter_fraction'] - share) < 1e-4
		and after['state'] == 'trimmed'
		and after['reads'] == 3000,
		str(before),
	)


def test_empty_first_read():
	write_reads('1.fq', [('r0', '', ''), *data.one[1:]])
	bloodmap(*data.mapping, '-1', '1.fq', '-2', data.reads2, '-o', 'x.bed', '--call-peaks', 'x.np', '--signal', 'x.fw')
	check('an empty first read', len(rows('x.bed')) > 3900)
