"""What peaks and signal should be, computed the slow and simple way, and readers of figwig and bigWig files."""

import json
import math
import struct
import zlib

from common import check, data, read_bytes, rows

GENOME_SIZE = 710000
P_VALUE = 0.01
"""The settings of `common.PEAK_OPTIONS`."""

HOLES = [('chrA', 50000, 90000), ('chrB', 100, 60000), ('chrB', 59000, 61000), ('chrB', 61000, 61001)]
"""Regions to exclude, some of which overlap."""

PEAK_WIDTH = 150
LOCAL_WIDTH = 10000


def fragments():
	"""The fragments of the simulated pairs."""
	return rows(data.bulk)


def cell_fragments():
	return rows(data.by_cell)


def fragments_per_cell():
	count = {}
	for x in cell_fragments():
		count[x[3]] = count.get(x[3], 0) + 1
	return count


def cuts_of(x):
	"""The two cut bases of a fragment."""
	return int(x[1]), int(x[2]) - 1


def hits(x, regions):
	"""How many cuts of a fragment lie in regions; those in two regions count once."""
	return sum(any(n == x[0] and a <= i < b for n, a, b in regions) for i in cuts_of(x))


def spread(lines, width, genome=None):
	"""For each sequence, the cuts within the window of `width` around each base."""
	out = {}
	for name, s in (genome or data.genome).items():
		change = [0] * (len(s) + 2 * width + 1)
		for x in lines:
			if x[0] == name:
				for i in (int(x[1]) - width // 2, int(x[2]) - (width - width // 2)):
					change[max(i, 0)] += 1
					change[max(i + width, 0)] -= 1
		total = 0
		for i, v in enumerate(change):
			total += v
			change[i] = total
		out[name] = change[: len(s)]
	return out


def per_base(lines, width=1):
	"""The signal as `read_figwig` gives it."""
	return {(n, i): {'cuts': v} for n, d in spread(lines, width).items() for i, v in enumerate(d) if v}


def per_cell(lines, cells):
	"""Cuts per base and cell as `read_figwig` gives them."""
	out = {}
	for x in lines:
		for i in cuts_of(x):
			if x[3] in cells and 0 <= i < len(data.genome[x[0]]):
				row = out.setdefault((x[0], i), {})
				row[x[3]] = row.get(x[3], 0) + 1
	return out


def in_peaks(lines, cells, peaks):
	"""Cuts per peak and cell, for peaks given as (sequence, start, end, base that stands for the peak)."""
	out = {}
	for name, a, b, at in peaks:
		for x in lines:
			n = hits(x, [(name, a, b)])
			if n and x[3] in cells:
				row = out.setdefault((name, at), {})
				row[x[3]] = row.get(x[3], 0) + n
	return out


def simple_peaks(lines, size, cutoff, gap=100, shortest=150, width=PEAK_WIDTH):
	"""Peaks by MACS3's rules: more cuts nearby than a Poisson distribution allows with the mean of the genome or its surroundings."""
	mean = 2 * len(lines) * width / size
	near, far, seen = spread(lines, width), spread(lines, LOCAL_WIDTH), {}

	def enriched(t, local):
		if (t, local) not in seen:
			m = max(mean, local * width / LOCAL_WIDTH)
			seen[t, local] = 1 - math.fsum(math.exp(k * math.log(m) - m - math.lgamma(k + 1)) for k in range(t + 1)) < cutoff
		return seen[t, local]

	out = []
	for name in data.genome:
		found = []
		for i, (t, local) in enumerate(zip(near[name], far[name])):
			if t > mean and enriched(t, local):
				if found and i - found[-1][1] <= gap:
					found[-1][1] = i + 1
				else:
					found.append([i, i + 1])
		out += [(name, a, b) for a, b in found if b - a >= shortest]
	return out


def varints(raw):
	"""Running sums of the numbers in `raw`, each of 7 bits per byte with the lowest first."""
	out = []
	x = shift = last = 0
	for b in raw:
		x |= (b & 127) << shift
		shift += 7
		if b < 128:
			last += x
			out.append(last)
			x = shift = 0
	return out


SPARSE, RUNS, DENSE, CELLS = 0, 4, 1, 3
"""Forms of a chunk: positions with values, where each new value begins, all values, and values of a few of many tracks."""


def chunk_values(c, form, code, tile, tracks):
	"""Yields (track, base in the tile, value) of a chunk."""
	width = {0: 'B', 1: 'H', 2: 'I', 7: ''}[code]

	def values(at, n):
		return struct.unpack_from(f'<{n}{width}', c, (at + 3) // 4 * 4) if width else (1,) * n

	if form == CELLS:
		n = struct.unpack_from('<I', c)[0]
		slots = struct.unpack_from(f'<{n}I', c, 4)
		ends = struct.unpack_from(f'<{n + 1}I', c, 4 + 4 * n)
		bases = struct.unpack_from(f'<{ends[-1]}H', c, 8 + 8 * n)
		found = values(8 + 8 * n + 2 * ends[-1], ends[-1])
		for j in range(n):
			for i in range(ends[j], ends[j + 1]):
				yield slots[j], bases[i], found[i]
		return
	if form == DENSE:
		for i, v in enumerate(values(0, tile * tracks)):
			yield i // tile, i % tile, v
		return
	n, *sizes = struct.unpack_from(f'<{tracks + 1}I', c)
	at = 4 + 4 * tracks
	found = iter(values(at + sum(sizes), n))
	for track, size in enumerate(sizes):
		bases = varints(c[at : at + size])
		at += size
		for base, after in zip(bases, [*bases[1:], tile]):
			v = next(found)
			for i in range(base, after if form == RUNS else base + 1):
				yield track, i, v
	assert next(found, None) is None


def read_figwig(path):
	"""Names of the tracks and nonzero values, {(sequence, base): {track: value}}, of a figwig file whose tracks form one group.

	Verifies all checksums, and checks that each track has the narrowest type that holds its values.
	"""
	d = read_bytes(path)
	head = struct.unpack('<IHHIHHIIIIQQQQQQQQIII20s', d[:128])
	assert head[0] == 0x57474946 and head[20] == zlib.crc32(d[:104] + bytes(4) + d[108:128]) and head[17] == len(d)
	tile, sequences, table, index = head[3], head[6], head[10], head[12]
	tracks = json.loads(d[head[14] : head[14] + head[15]])['tracks']
	names = [x['name'] for x in tracks]
	assert head[9] == zlib.crc32(d[table : index + 8])
	first, at, n = [], table, 0
	for _ in range(sequences):
		size = struct.unpack_from('<H', d, at)[0]
		length = struct.unpack_from('<Q', d, at + 2 + size)[0]
		first.append((n, d[at + 2 : at + 2 + size].decode()))
		n += -(-length // tile)
		at += 10 + size
	at = struct.unpack_from('<Q', d, index)[0]
	runs, crc = struct.unpack_from('<II', d, at)
	chunks, size = struct.unpack_from('<II', d, at + 8 + 32 * runs)
	text = at + 16 + 32 * runs
	assert crc == zlib.crc32(d[at + 8 : text + size])
	columns = zlib.decompress(d[text : text + size])

	def column(offset, code):
		return struct.unpack_from(f'<{chunks}{code}', columns, offset * chunks)

	assert list(column(0, 'I')) == sorted(set(column(0, 'I')))
	out, at = {}, 128
	for t, kind, size, full, crc in zip(column(0, 'I'), column(4, 'B'), column(5, 'I'), column(9, 'I'), column(13, 'I')):
		c = d[at : at + size]
		at += size
		assert crc == zlib.crc32(c)
		c = c if kind & 128 else zlib.decompress(c)
		assert len(c) == full
		start, name = [x for x in first if x[0] <= t][-1]
		for track, base, v in chunk_values(c, kind & 7, (kind >> 3) & 15, tile, len(tracks)):
			if v:
				out.setdefault((name, (t - start) * tile + base), {})[names[track]] = v
	high = dict.fromkeys(names, 0)
	for row in out.values():
		for k, v in row.items():
			high[k] = max(high[k], v)
	kinds = {x['name']: x['dtype'] for x in tracks}
	narrowest = {k: 'uint8' if v < 1 << 8 else 'uint16' if v < 1 << 16 else 'uint32' for k, v in high.items()}
	check(f'narrowest types in {path}', kinds == narrowest, ' '.join(sorted(set(kinds.values()))))
	return names, out


def bigwig_index(d, at):
	"""The extents (sequence, start, sequence, end) and the bytes of all sections below the index at byte `at`, by walking its nodes."""
	magic, _, count = struct.unpack_from('<IIQ', d, at)
	assert magic == 0x2468ACE0
	out = []

	def walk(node, extent):
		leaf, items = struct.unpack_from('<BxH', d, node)
		own = []
		for i in range(items):
			if leaf:
				*own_extent, place, size = struct.unpack_from('<4I2Q', d, node + 4 + 32 * i)
				out.append((*own_extent, zlib.decompress(d[place : place + size])))
			else:
				*own_extent, below = struct.unpack_from('<4IQ', d, node + 4 + 24 * i)
				walk(below, own_extent)
			own.append(own_extent)
		assert extent == [*own[0][:2], *own[-1][2:]], 'the extent of a node is not that of what is below it'

	walk(at + 48, list(struct.unpack_from('<4I', d, at + 16)))
	assert len(out) == count and [x[:2] for x in out] == sorted(x[:2] for x in out)
	return out


def bigwig_names(d, at):
	"""The names, numbers and lengths of the sequences, in the order of the leaves of their tree."""
	magic, _, key, _, count = struct.unpack_from('<4IQ', d, at)
	assert magic == 0x78CA8C91
	out = []

	def walk(node, first):
		leaf, items = struct.unpack_from('<BxH', d, node)
		for i in range(items):
			name, value = struct.unpack_from(f'<{key}sQ', d, node + 4 + (key + 8) * i)
			assert i > 0 or first in (None, name), 'the first name of a node is not that in the node above'
			if leaf:
				out.append((name.rstrip(b'\0').decode(), value & 0xFFFFFFFF, value >> 32))
			else:
				walk(value, name)

	walk(at + 32, None)
	assert len(out) == count
	return out


def read_bigwig(path):
	"""The names in the order of their tree, the lengths and the values of each sequence, the summaries as {bases: [records]}, and the
	figures of the whole file."""
	d = read_bytes(path)
	magic, version, levels, names_at, _, index, _, _, _, total, most, _ = struct.unpack_from('<IHHQQQHHQQIQ', d)
	assert magic == 0x888FFC26 == struct.unpack('<I', d[-4:])[0] and version == 4
	names = bigwig_names(d, names_at)
	name_of = {i: n for n, i, _ in names}
	values = {n: [] for n, _, _ in names}
	for seq, start, _, end, raw in bigwig_index(d, index):
		own_seq, own_start, own_end, _, _, kind, count = struct.unpack_from('<5IBxH', raw)
		assert (own_seq, own_start, own_end, kind) == (seq, start, end, 1) and len(raw) == 24 + 12 * count <= most
		for a, b, v in struct.iter_unpack('<IIf', raw[24:]):
			row = values[name_of[seq]]
			assert a == len(row) and b > a, 'the runs do not cover every base once'
			row += [v] * (b - a)
	summaries = {}
	for i in range(levels):
		bases, data_at, own_index = struct.unpack_from('<IxxxxQQ', d, 64 + 24 * i)
		found = [x for *_, raw in bigwig_index(d, own_index) for x in struct.iter_unpack('<4I4f', raw)]
		assert struct.unpack_from('<I', d, data_at)[0] == len(found)
		summaries[bases] = [(name_of[x[0]], *x[1:]) for x in found]
	return [n for n, _, _ in names], {n: size for n, _, size in names}, values, summaries, struct.unpack_from('<Q4d', d, total)


def summary_of(values, bases):
	"""What a summary of a bigWig file should hold."""
	out = []
	for name, row in values.items():
		for a in range(0, len(row), bases):
			x = row[a : a + bases]
			out.append((name, a, a + len(x), len(x), min(x), max(x), sum(x), sum(v * v for v in x)))
	return out
