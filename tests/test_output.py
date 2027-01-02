"""Formats and order of the mapped reads, and what happens to the files that a run writes."""

import gzip
import os
import random
import stat
import subprocess

from common import (
	BARCODE,
	PEAK_OPTIONS,
	bloodmap,
	check,
	data,
	flip,
	last_line,
	raw_run,
	read_bytes,
	rows,
	simulate_pairs,
	stops,
	write_genome,
	write_reads,
	write_rows,
)

BGZF_END = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')


def blocks_of(raw):
	"""The number of blocks of a BGZF file, or None if it is not one from start to end."""
	at = n = 0
	while at < len(raw):
		if raw[at : at + 4] != b'\x1f\x8b\x08\x04' or raw[at + 12 : at + 16] != b'BC\x02\x00':
			return None
		at += int.from_bytes(raw[at + 16 : at + 18], 'little') + 1
		n += 1
	return n if at == len(raw) and raw.endswith(BGZF_END) else None


def test_compressed():
	write_reads('b32.fq', [(n, s + flip(s), q * 2) for n, s, q in data.codes])
	write_rows('list.txt', [[c] for c in data.cells[:10]])
	write_rows('names.txt', [[f'cell-{i}', c] for i, c in enumerate(data.cells)])
	cases = {
		'bulk': data.mapping,
		'cells': [*data.mapping, *data.barcodes],
		f'{2 * BARCODE}-base barcodes': [*data.mapping, '-b', 'b32.fq'],
		'known barcodes': [*data.mapping, *data.barcodes, '--barcode-whitelist', 'list.txt'],
		'low qualities': [*data.mapping, '-q', '0'],
		'translated barcodes': [*data.mapping, *data.barcodes, '--barcode-translate', 'names.txt'],
	}
	cases = {name: [*options, *data.pair] for name, options in cases.items()}
	cases['single reads'] = [*data.mapping, *data.single]
	for name, options in cases.items():
		bloodmap(*options, '-o', 'x.bed')
		bloodmap(*options, '-o', 'x.bed.gz')
		raw = read_bytes('x.bed.gz')
		text = gzip.decompress(raw)
		check(
			'compressed output, ' + name,
			text == read_bytes('x.bed') and len(text) > 1000 and blocks_of(raw),
			f'{len(text)} bytes',
		)


def test_pipes():
	"""A named pipe gets the bytes that a file gets, compressed ones too."""
	for name in ('x.bed', 'x.bed.gz'):
		bloodmap(*data.mapping, *data.pair, '-o', name)
		os.mkfifo('pipe-' + name)
		with open('got', 'wb') as f, subprocess.Popen(['timeout', '20', 'cat', 'pipe-' + name], stdout=f):
			bloodmap(*data.mapping, *data.pair, '-o', 'pipe-' + name, timeout=20)
		check(f'{name} to a pipe', read_bytes('got') == read_bytes(name), f'{len(read_bytes("got"))} bytes')


def test_pipes_of_one_writer():
	"""Two named pipes as reads give a note, as one program that fills both can wait for ever."""
	for name in ('in1', 'in2'):
		os.mkfifo(name)
	pairs = ((data.reads1, 'in1'), (data.reads2, 'in2'))
	feeds = [subprocess.Popen(['timeout', '20', 'sh', '-c', f'cat {file} > {name}']) for file, name in pairs]
	p = bloodmap(*data.mapping, '-1', 'in1', '-2', 'in2', '-o', 'x.bed', timeout=20)
	for x in feeds:
		x.wait()
	check('reads from two named pipes', read_bytes('x.bed') == read_bytes(data.bulk) and '2 inputs are pipes' in p.stderr, p.stderr[-300:])


def test_sequence_order():
	write_rows('order.txt', [['chrC'], ['chrA']])
	bloodmap(*data.mapping, *data.pair, '--chr-order', 'order.txt', '-o', 'x.bed')
	got = rows('x.bed')
	check(
		'sequence order',
		list(dict.fromkeys(x[0] for x in got)) == ['chrC', 'chrA', 'chrB'] and sorted(got) == sorted(rows(data.bulk)),
	)


def test_order_of_long_names():
	"""Lines have room for the names of all sequences that share a bin, whatever the order."""
	genome = {x: ''.join(random.choices('ACGT', k=3000)) for x in ('a', 'b' + 'z' * 999, 'c')}
	write_genome('some.fa', genome)
	bloodmap('index', '-r', 'some.fa', '-o', 'some.bloodmap')
	one, two, _ = simulate_pairs(genome, 12000, (60, 300))
	write_reads('1.fq', one)
	write_reads('2.fq', two)
	write_reads('b.fq', [(n, ''.join(random.choices('ACGT', k=BARCODE)), 'F' * BARCODE) for n, _, _ in one])
	write_rows('order.txt', [['c'], ['a']])
	usual = ['map', '-x', 'some.bloodmap', '-1', '1.fq', '-2', '2.fq', '-b', 'b.fq', '-o']
	bloodmap(*usual, 'x.tsv')
	for name in ('y.tsv', 'y.tsv.gz'):
		bloodmap(*usual, name, '--chr-order', 'order.txt')
	got = gzip.decompress(read_bytes('y.tsv.gz'))
	check('long names in another order', got == read_bytes('y.tsv') and sorted(rows('y.tsv')) == sorted(rows('x.tsv')))


def test_standard_streams():
	want = read_bytes(data.bulk)
	check('fragments to standard output', raw_run(*data.mapping, *data.pair, '-o', '-').stdout == want)
	with open('more.bed', 'wb') as f:
		f.write(b'first\n')
	with open('more.bed', 'ab') as f:
		subprocess.run([data.binary, *data.mapping, *data.pair, '-o', '-'], stdout=f, stderr=subprocess.DEVNULL)
	check('standard output is added to', read_bytes('more.bed') == b'first\n' + want)
	p = raw_run(*data.mapping, '-1', '-', '-2', data.reads2, '-o', '-', input=read_bytes(data.reads1))
	check('reads from standard input', p.stdout == want, p.stderr.decode()[-200:])
	os.mkfifo('pipe')
	reader = subprocess.Popen(['cat', 'pipe'], stdout=subprocess.PIPE)
	bloodmap(*data.mapping, *data.pair, '--qc', 'pipe')
	check('figures to a named pipe', reader.communicate()[0].startswith(b'{') and stat.S_ISFIFO(os.stat('pipe').st_mode))


def test_devices():
	bloodmap(*data.mapping, *data.pair, '-o', '/dev/null', '--qc', '/dev/null', '--signal', '/dev/null')
	check('/dev/null for all outputs', stat.S_ISCHR(os.stat('/dev/null').st_mode))
	p = bloodmap(*data.mapping, *data.pair, '-o', '/dev/full', '--qc', 'x.new', fails=True)
	check('a full disk', stops(p) and not os.path.exists('x.new'), last_line(p))


	for name in ('--signal', '--call-peaks', '--qc', '--report'):
		p = bloodmap(*data.mapping, *data.pair, *PEAK_OPTIONS, name, '/dev/full', fails=True)
		check(f'a full disk for {name}', stops(p), last_line(p))


def test_long_names():
	"""The longest names of sequences there can be, with which few lines fill a block."""
	genome = {x + 'z' * 999: ''.join(random.choices('ACGT', k=60000)) for x in 'ab'}
	write_genome('long.fa', genome)
	bloodmap('index', '-r', 'long.fa', '-o', 'long.bloodmap')
	one, two, _ = simulate_pairs(genome, 3000, (60, 300))
	write_reads('1.fq', one)
	write_reads('2.fq', two)
	for name in ('x.bed', 'x.bed.gz'):
		bloodmap('map', '-x', 'long.bloodmap', '-1', '1.fq', '-2', '2.fq', '-o', name)
	text = read_bytes('x.bed')
	check('names of 1000 characters', gzip.decompress(read_bytes('x.bed.gz')) == text and text.count(b'\n') > 2900)


def test_number_of_fragments():
	"""It is the same whether they are written or only counted."""
	for name, more in (('bulk', []), ('cells', data.barcodes)):
		p = bloodmap(*data.mapping, *data.pair, *more, '-o', 'x.bed')
		q = bloodmap(*data.mapping, *data.pair, *more, '--signal', 'x.fw')
		n = len(rows('x.bed'))
		check(f'fragments of {name}', f'wrote {n} fragments' in p.stderr and f'Sorted {n} fragments' in q.stderr, q.stderr)


def test_files_that_exist():
	with open('old.bed', 'w') as f:
		f.write('old')
	os.chmod('old.bed', 0o640)
	os.symlink('old.bed', 'link.bed')
	bloodmap(*data.mapping, *data.pair, '-o', 'link.bed')
	check(
		'a link and permissions stay',
		os.path.islink('link.bed')
		and read_bytes('old.bed') == read_bytes(data.bulk)
		and os.stat('old.bed').st_mode & 0o777 == 0o640,
	)


def test_tables():
	bloodmap(*data.mapping, *data.pair, '--call-peaks', 'x.np', '--qc', 'x.json')
	bloodmap(*data.mapping, *data.pair, '--call-peaks', 'x.np.gz', '--qc', 'x.json.gz')
	check(
		'tables that end in .gz are compressed',
		all(gzip.decompress(read_bytes(x + '.gz')) == read_bytes(x) for x in ('x.np', 'x.json')),
	)
	check('no temporary files stay', sorted(os.listdir()) == ['x.json', 'x.json.gz', 'x.np', 'x.np.gz'], str(os.listdir()))
