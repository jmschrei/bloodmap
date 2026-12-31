"""Forms of input: FASTQ and FASTA, compression, pipes, several files, names and parts of reads."""

import bz2
import gzip
import lzma
import subprocess

from common import (
	bloodmap,
	check,
	data,
	last_line,
	raw_run,
	read_bytes,
	refused,
	rows,
	stops,
	write_bytes,
	write_reads,
	write_rows,
)
from test_index import as_bgzf


def test_forms():
	kinds = {
		'fasta': dict(fasta=True),
		'wrapped fasta': dict(fasta=True, wrap=20),
		'wrapped fastq': dict(wrap=20),
		'CRLF': dict(end='\r\n'),
		'gzip': dict(opener=gzip.open),
	}
	for name, kind in kinds.items():
		write_reads('1', data.one, **kind)
		write_reads('2', data.two, **kind)
		bloodmap(*data.mapping, '-1', '1', '-2', '2', '-o', 'x.bed')
		check(name + ' input', read_bytes('x.bed') == read_bytes(data.bulk))
	numbered = [[(f'{n}/{i}', *x) for n, *x in reads] for i, reads in ((1, data.one), (2, data.two))]
	for name, pair, ends in (
		('CRLF behind numbered names', numbered, ('\r\n', '\r\n')),
		('CRLF in one file', (data.one, data.two), ('\r\n', '\n')),
	):
		for i in (0, 1):
			write_reads(f'{i + 1}', pair[i], end=ends[i])
		bloodmap(*data.mapping, '-1', '1', '-2', '2', '-o', 'x.bed')
		check(name, read_bytes('x.bed') == read_bytes(data.bulk))
	write_bytes('mark.fq', b'\xef\xbb\xbf' + read_bytes(data.reads1))
	bloodmap(*data.mapping, '-1', 'mark.fq', '-2', data.reads2, '-o', 'x.bed')
	check('reads behind a byte order mark', read_bytes('x.bed') == read_bytes(data.bulk))


def test_end_marker():
	"""BGZF files without the empty block at their end are read whole, with one note for all of them."""
	for name, file in (('1.gz', data.reads1), ('2.gz', data.reads2)):
		raw = as_bgzf(read_bytes(file))
		check('the simulated file has an end marker', raw.endswith(b'\0' * 9))
		write_bytes(name, raw[:-28])
	p = bloodmap(*data.mapping, '-1', '1.gz', '-2', '2.gz', '-o', 'x.bed')
	noted = p.stderr.count('no end marker of BGZF') == 1 and '1.gz and 1 more' in p.stderr
	check('BGZF without end markers', noted and read_bytes('x.bed') == read_bytes(data.bulk), p.stderr[-300:])


def test_several_files():
	write_reads('p1.fq', data.one[:1500])
	write_reads('p2.fq', data.one[1500:])
	write_reads('q1.fq', data.two[:1500])
	write_reads('q2.fq', data.two[1500:])
	bloodmap(*data.mapping, '-1', 'p?.fq', '-2', 'q1.fq,q2.fq', '-o', 'x.bed')
	check('several files', read_bytes('x.bed') == read_bytes(data.bulk))
	write_reads('a,b.fq', data.one)
	bloodmap(*data.mapping, '-1', 'a,b.fq', '-2', data.reads2, '-o', 'x.bed')
	check('a comma in a file name', read_bytes('x.bed') == read_bytes(data.bulk))


def write_lanes(borders, form='gzip'):
	"""Splits the simulated reads into files at these records, and returns the options that name them. In the `mixed` form the
	first reads are gzip files, the second ones BGZF and the barcodes plain."""
	lanes = []
	for option, reads, kind in (('-1', data.one, 'gzip'), ('-2', data.two, 'bgzf'), ('-b', data.codes, 'plain')):
		names = []
		for i, (a, b) in enumerate(zip(borders, borders[1:])):
			names.append(f'lane{i}{option}.fq')
			write_reads(names[-1], reads[a:b])
			text = read_bytes(names[-1])
			if form == 'gzip' or kind == 'gzip':
				write_bytes(names[-1], gzip.compress(text, 1))
			elif kind == 'bgzf':
				write_bytes(names[-1], as_bgzf(text))
		lanes += [option, ','.join(names)]
	return lanes


def test_lanes():
	"""gzip files are read side by side, with the output of a run on the joined reads."""
	n = len(data.one)
	even = [0, n // 4, n // 2, 3 * n // 4, n]
	for name, borders, form, count in (
		('even', even, 'gzip', 4),
		('uneven', [0, 1, 30, n - 1, n], 'gzip', 4),
		('mixed', even, 'mixed', 4),
		('many', list(range(0, n + 1, n // 20)), 'gzip', 16),
	):
		p = bloodmap(*data.mapping, *write_lanes(borders, form), '-o', 'x.bed')
		check(f'{name} lanes', read_bytes('x.bed') == read_bytes(data.by_cell))
		check(f'{name} lanes are read side by side', f'Reading {count} lanes side by side.' in p.stderr, p.stderr[-300:])
	lanes = write_lanes(even)
	write_rows('list.txt', [[x] for x in data.cells])
	options = [*data.mapping, '--barcode-whitelist', 'list.txt']
	bloodmap(*options, *data.pair, *data.barcodes, '-o', 'whole.bed', '--qc', 'whole.json')
	bloodmap(*options, *lanes, '-o', 'x.bed', '--qc', 'x.json')
	check('lanes with a whitelist', read_bytes('x.bed') == read_bytes('whole.bed'))
	whole, own = ([x for x in read_bytes(y).split(b'\n') if b'"trimming"' not in x] for y in ('whole.json', 'x.json'))
	check('quality figures of lanes but the sample of the first file', whole == own)


def test_broken_lanes():
	n = len(data.one)
	lanes = write_lanes([0, n // 2, n])
	whole = read_bytes('lane1-2.fq')
	write_bytes('lane1-2.fq', whole[: len(whole) // 2])
	refused('a damaged lane', *data.mapping, *lanes, '-o', 'x.bed', says='lane1-2.fq')
	write_reads('lane0-2.fq', data.two[: n // 2 - 1], opener=gzip.open)
	write_bytes('lane1-2.fq', whole)
	refused('a lane with a read less', *data.mapping, *lanes, '-o', 'x.bed', says='different numbers of records')


def test_two_damaged_files():
	"""The first of them is named, whichever thread meets its damage first."""
	for x in '12':
		whole = gzip.compress(read_bytes(data.reads1 if x == '1' else data.reads2))
		write_bytes(f'cut{x}.gz', whole[: len(whole) // 2])
	said = {last_line(bloodmap(*data.mapping, '-1', 'cut1.gz', '-2', 'cut2.gz', '-o', 'x.bed', fails=True)) for _ in range(8)}
	check('the first of two damaged files is named', len(said) == 1 and 'cut1.gz' in said.pop(), str(said))


def test_many_reads():
	"""More reads than a round takes, so that some are decoded while others are mapped."""
	times = 200
	for form in ('plain', 'gzip'):
		args = []
		for option, reads in (('-1', data.one), ('-2', data.two), ('-b', data.codes)):
			write_reads('few.fq', reads)
			text = read_bytes('few.fq')
			zipped = form == 'gzip' and option == '-1'
			write_bytes(f'many{option}.fq', gzip.compress(text, 1) * times if zipped else text * times)
			args += [option, f'many{option}.fq']
		p = bloodmap(*data.mapping, *args, '-o', 'x.bed')
		want = [[*x[:4], str(min(255, times * int(x[4])))] for x in rows(data.by_cell)]
		check(f'{times * len(data.one)} {form} reads', rows('x.bed') == want, p.stderr[-300:])
		check(f'their number, {form}', f'Number of reads: {2 * times * len(data.one)}.' in p.stderr, p.stderr[-300:])


def test_single_reads_from_a_pipe():
	"""Nothing is taken from a pipe to look at ahead."""
	bloodmap(*data.mapping, *data.single, '-o', 'x.bed', '--adapter', 'none')
	for form, content in (('plain', read_bytes(data.reads1)), ('gzip', gzip.compress(read_bytes(data.reads1)))):
		p = raw_run(*data.mapping, '-1', '-', '-o', 'y.bed', '--qc', 'x.json', input=content)
		check(f'{form} single reads from a pipe', p.returncode == 0 and read_bytes('y.bed') == read_bytes('x.bed'), p.stderr.decode())


def test_closed_standard_input():
	"""A file that is opened then has the number of the standard input."""
	command = ['bash', '-c', 'exec "$@" <&-', 'x', data.binary, *data.mapping, *data.pair, '-o', 'x.bed']
	p = subprocess.run(list(map(str, command)), capture_output=True, text=True)
	check('without a standard input', p.returncode == 0 and read_bytes('x.bed') == read_bytes(data.bulk), p.stderr)


def test_blank_lines():
	"""Those behind the last record of a file are none, also if the reads are kept as text."""
	text = read_bytes(data.reads1)
	for count in (1, 3, 4, 9):
		write_bytes('1.fq', text + b'\n' * count)
		for name, more in (('packed', []), ('text', ['--read-format', 'r1:0:49'])):
			p = bloodmap(*data.mapping, '-1', '1.fq', '-2', data.reads2, '-o', f'{name}.bed', *more)
			check(f'{count} blank lines, {name}', len(rows(f'{name}.bed')) == len(rows(data.bulk)), p.stderr)


def test_out_of_step():
	"""A read that is missing in the middle of a file, with as many reads in all, whatever holds the text."""
	ways = {'plain': lambda x: x, 'gzip': gzip.compress, 'bgzf': as_bgzf}
	n = len(data.one)
	late = {x: y[: n // 2] + y[n // 2 + 1 :] + [(y[0][0], *y[0][1:])] for x, y in (('2', data.two), ('b', data.codes))}
	for name, form in ways.items():
		for x, y in (('1', data.one), ('2', data.two), ('b', data.codes), ('late2', late['2']), ('lateb', late['b'])):
			write_reads('x', y)
			write_bytes(f'{x}.{name}', form(read_bytes('x')))
	for a in ways:
		for b in ways:
			for more in ([], ['--read-format', 'r1:0:49']):
				p = bloodmap(*data.mapping, '-1', f'1.{a}', '-2', f'late2.{b}', '-o', 'x.bed', *more, fails=True)
				told = f'read {n // 2 + 1} has ' in p.stderr
				check(f'mates out of step, {a} and {b}, {"text" if more else "usual"}', stops(p, 'same order') and told, last_line(p))
		for more in ([], ['--barcode-whitelist', 'list.txt'], ['--read-format', 'r1:0:49']):
			write_rows('list.txt', [[x] for x in data.cells])
			args = [*data.mapping, '-1', f'1.{a}', '-2', f'2.{a}', '-b', f'lateb.{a}', '-o', 'x.bed', *more]
			p = bloodmap(*args, fails=True)
			check(f'barcodes out of step, {a}, {" ".join(more[:1])}', stops(p, '-1 and -b'), last_line(p))
			p = bloodmap(*args, '--force')
			check(f'and with --force, {a}, {" ".join(more[:1])}', p.returncode == 0)


def test_no_final_line_end():
	"""Two files whose last line has no end, with record counts around the 64 whose lines the program marks."""
	for count in (4095, 4096):
		one = (data.one * 2)[:count]
		two = (data.two * 2)[:count]
		for name, reads in (('1.fq', one), ('2.fq', two)):
			write_reads(name, reads)
			write_reads('whole.' + name, reads * 2)
			write_bytes(name, read_bytes(name).rstrip(b'\n'))
			options = data.mapping
		bloodmap(*options, '-1', 'whole.1.fq', '-2', 'whole.2.fq', '-o', 'whole.bed')
		bloodmap(*options, '-1', '1.fq,1.fq', '-2', '2.fq,2.fq', '-o', 'x.bed')
		same = read_bytes('x.bed') == read_bytes('whole.bed') and len(rows('x.bed')) > 3900
		check(f'no final line end, {count} records', same)


def test_fasta():
	write_reads('1.fa', data.one, fasta=True)
	p = raw_run(*data.mapping, '-1', '-', '-2', data.reads2, '-o', '-', input=read_bytes('1.fa'))
	check('FASTA from a pipe', p.stdout == read_bytes(data.bulk), p.stderr.decode()[-200:])
	write_reads('small.fa', data.one[:9], fasta=True)
	write_reads('small.fa.gz', data.one[:9], fasta=True, opener=gzip.open)
	write_reads('few.fq', data.two[:9])
	for x in ('small.fa', 'small.fa.gz'):
		bloodmap(*data.mapping, '-1', x, '-2', 'few.fq', '-o', x + '.bed')
	check('small gzipped FASTA', len(rows('small.fa.bed')) > 5 and read_bytes('small.fa.bed') == read_bytes('small.fa.gz.bed'))


def test_parts_of_reads():
	joined = [(n, c + s, cq + q) for (n, s, q), (_, c, cq) in zip(data.one, data.codes)]
	write_reads('joined.fq', joined)
	bloodmap(
		*data.mapping, '-1', 'joined.fq', '-2', data.reads2, '-b', 'joined.fq', '--read-format', 'bc:0:15,r1:16:-1', '-o', 'x.bed'
	)
	check('--read-format', read_bytes('x.bed') == read_bytes(data.by_cell))


def test_broken_files():
	whole = gzip.compress(read_bytes(data.reads1))
	write_bytes('cut.gz', whole[: len(whole) // 2])
	write_reads('bad.fq', [(n, s, q[:-1]) if i == 5 else (n, s, q) for i, (n, s, q) in enumerate(data.one)])
	write_reads('short.fq', data.one[:-1])
	for name, path in (
		('truncated gzip', 'cut.gz'),
		('quality of the wrong length', 'bad.fq'),
		('unequal files', 'short.fq'),
		('missing file', 'none.fq'),
	):
		p = bloodmap(*data.mapping, '-1', path, '-2', data.reads2, '-o', 'x.bed', fails=True)
		check(name + ' is an error', stops(p), last_line(p))
	text = read_bytes(data.reads1)
	middle = text.index(b'@', 100000)
	write_bytes('mixed.gz', as_bgzf(text[:middle]) + gzip.compress(text[middle:]))
	refused('BGZF before plain gzip', *data.mapping, '-1', 'mixed.gz', '-2', data.reads2, '-o', 'x.new', says='plain gzip')


def test_other_formats():
	text, bed = read_bytes(data.reads1), read_bytes(data.bulk)
	cases = [
		('a BED file', bed, 'neither FASTQ nor FASTA'),
		('a small gzipped BED file', gzip.compress(bed[:200]), 'neither FASTQ nor FASTA'),
		('bzip2', bz2.compress(text), 'bzip2'),
		('xz', lzma.compress(text), 'xz'),
		('zstd', b'\x28\xb5\x2f\xfd' + b'x' * 100, 'zstd'),
		('SAM', b'@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:400000\n', 'a SAM file'),
		('BAM', gzip.compress(b'BAM\1' + b'\0' * 100), 'a BAM'),
	]
	for name, content, says in cases:
		write_bytes('odd', content)
		refused(f'{name} as reads', *data.mapping, '-1', 'odd', '-2', data.reads2, '-o', 'x.new', says=says)
		p = raw_run(*data.mapping, '-1', '-', '-2', data.reads2, '-o', 'x.new', input=content)
		check(f'{name} from a pipe is refused', p.returncode == 1 and says in p.stderr.decode(), p.stderr.decode()[-200:])


def test_names():
	other = [(f'other{i}', s, q) for i, (_, s, q) in enumerate(data.two)]
	write_reads('other.fq', other)
	write_reads('shifted.fq', data.two[1:] + data.two[:1])
	for name in ('other.fq', 'shifted.fq'):
		options = data.mapping
		refused(
			f'{name} as mates', *options, *data.single, '-2', name, '-o', 'x.new', says='--force'
		)
	bloodmap(*data.mapping, *data.single, '-2', 'other.fq', '--force', '-o', 'x.bed')
	check('--force with other names', read_bytes('x.bed') == read_bytes(data.bulk))
	for end in '/._:':
		for k, reads in ((1, data.one), (2, data.two)):
			write_reads(f'{k}.fq', [(f'{n}{end}{k} more', s, q) for n, s, q in reads])
		bloodmap(*data.mapping, '-1', '1.fq', '-2', '2.fq', '-o', 'x.bed')
		check(f'names that end in {end}1 and {end}2', read_bytes('x.bed') == read_bytes(data.bulk))
