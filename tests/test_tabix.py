"""The index of compressed fragments, read the way tabix does."""

import gzip
import os
import random
import struct
import zlib

from common import bloodmap, check, data, read_bytes, rows, write_rows


def read_index(path):
	"""The names, and for each its bins with their chunks and the first place of each window."""
	raw, at = gzip.decompress(read_bytes(path)), 36
	head = struct.unpack('<4s8i', raw[:at])
	names = raw[at : at + head[8]].decode().split('\0')[:-1]
	at += head[8]
	out = {}

	def take(form):
		nonlocal at
		at += struct.calcsize(form)
		return struct.unpack(form, raw[at - struct.calcsize(form) : at])

	for name in names:
		bins = {}
		for _ in range(take('<i')[0]):
			number, chunks = take('<Ii')
			bins[number] = [take('<QQ') for _ in range(chunks)]
		out[name] = bins, take(f'<{take("<i")[0]}Q')
	return head, out, at == len(raw)


def text_between(raw, start, end):
	"""The text from one place of a BGZF file to another."""
	out, block, skip = b'', start >> 16, start & 65535
	while (block << 16) < end:
		size = int.from_bytes(raw[block + 16 : block + 18], 'little') + 1
		text = zlib.decompress(raw[block + 18 : block + size - 8], -15)
		out += text[skip : end & 65535 if block == end >> 16 else None]
		block, skip = block + size, 0
	return out


def query(raw, index, name, start, end):
	"""The lines that overlap with `[start, end)`, found by the index."""
	bins, windows = index[name]
	if start >> 14 >= len(windows):
		return []
	least, wanted = windows[start >> 14], [0]
	for shift, first in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
		wanted += range(first + (start >> shift), first + ((end - 1) >> shift) + 1)
	found = set()
	for number in wanted:
		for a, b in bins.get(number, []):
			if b > least:
				found.update(text_between(raw, a, b).splitlines())
	lines = [x.decode().split('\t') for x in found]
	return sorted(x for x in lines if x[0] == name and int(x[1]) < end and int(x[2]) > start)


def test_tabix():
	write_rows('order.txt', [['chrC'], ['chrA']])
	for case, options in (
		('bulk', data.pair),
		('cells', [*data.pair, *data.barcodes]),
		('single reads', data.single),
		('another order', [*data.pair, '--chr-order', 'order.txt']),
	):
		bloodmap(*data.mapping, *options, '-o', 'x.bed.gz')
		bloodmap(*data.mapping, *options, '-o', 'x.bed')
		lines, raw = rows('x.bed'), read_bytes('x.bed.gz')
		head, index, whole = read_index('x.bed.gz.tbi')
		check(f'head of the index, {case}', head[0] == b'TBI\1' and head[2:8] == (65536, 1, 2, 3, 35, 0) and whole)
		check(f'sequences of the index, {case}', list(index) == list(dict.fromkeys(x[0] for x in lines)), str(list(index)))
		good = True
		for i in range(60):
			name = random.choice(list(data.genome))
			start = random.randrange(len(data.genome[name])) if i % 3 else random.randrange(3) * 16384
			end = start + random.choice((1, 50, 16384, 100000))
			want = sorted(x for x in lines if x[0] == name and int(x[1]) < end and int(x[2]) > start)
			good &= query(raw, index, name, start, end) == want
		check(f'regions by the index, {case}', good)
	bloodmap(*data.mapping, *data.pair, '-o', 'y.bed')
	check('text has no index', not os.path.exists('y.bed.tbi'))
