"""Building and checking an index."""

import gzip
import random
import struct
import zlib

from common import bloodmap, check, data, last_line, read_bytes, refused, stops, write_bytes


def as_bgzf(raw, size=30000):
	"""BGZF, as bgzip writes it."""
	out = b''
	for i in range(0, len(raw) + size, size):
		part = raw[i : i + size]
		packer = zlib.compressobj(6, zlib.DEFLATED, -15)
		body = packer.compress(part) + packer.flush()
		out += struct.pack('<4BI2BH2BHH', 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(body) + 25) + body
		out += struct.pack('<II', zlib.crc32(part), len(part))
	return out


def test_forms_of_the_reference():
	"""Every form of the same reference gives the same bytes."""
	raw = read_bytes(data.reference)
	text = raw.decode()
	forms = {
		'gzip': gzip.compress(raw),
		'two gzip members': gzip.compress(raw[:300001]) + gzip.compress(raw[300001:]),
		'BGZF': as_bgzf(raw),
		'CRLF': raw.replace(b'\n', b'\r\n'),
		'lower case': '\n'.join(x if x.startswith('>') else x.lower() for x in text.split('\n')).encode(),
		'blanks and blank lines': raw.replace(b'\n', b' \n\n'),
		'a byte order mark': b'\xef\xbb\xbf' + raw,
		'a byte order mark in gzip': gzip.compress(b'\xef\xbb\xbf' + raw),
		'a byte order mark in BGZF': as_bgzf(b'\xef\xbb\xbf' + raw),
		'no final line end': raw.rstrip(),
		'one line per sequence': ''.join(f'>{n} a comment\n{s}\n' for n, s in data.genome.items()).encode(),
	}
	for name, content in forms.items():
		write_bytes('form.fa', content)
		bloodmap('index', '-r', 'form.fa', '-o', 'form.bloodmap', '-t', data.threads)
		check(f'a reference with {name}', read_bytes('form.bloodmap') == read_bytes(data.index))
	bad = {
		'FASTQ': read_bytes(data.reads1),
		'two sequences of one name': b'>a\nACGT\n>a\nACGT\n',
		'a sequence without a name': b'>\nACGT\n',
		'a name of 1001 characters': b'>' + b'a' * 1001 + b'\nACGT\n',
		'no sequences': b'',
		'only N': b'>a\n' + b'N' * 1000,
		'cut gzip': forms['gzip'][:50000],
		'cut BGZF': forms['BGZF'][:50000],
	}
	for name, content in bad.items():
		write_bytes('form.fa', content)
		refused(f'a reference with {name}', 'index', '-r', 'form.fa', '-o', 'x.new')


def test_end_marker_of_the_reference():
	"""A BGZF file without the empty block at its end may lack sequences, so it is read with a note."""
	whole = as_bgzf(read_bytes(data.reference))
	for name, content, count in (('with', whole, 0), ('without', whole[:-28], 1)):
		write_bytes('form.fa.gz', content)
		p = bloodmap('index', '-r', 'form.fa.gz', '-o', 'form.bloodmap')
		noted = p.stderr.count('no end marker of BGZF in form.fa.gz') == count
		check(f'a reference {name} an end marker', noted and read_bytes('form.bloodmap') == read_bytes(data.index), p.stderr)


def test_copies_in_the_reference():
	"""Building says what makes regions ambiguous."""
	text = read_bytes(data.reference).decode()
	name = next(iter(data.genome))
	for new, count in ((name + '_alt', 1), (name + '_apd_hap1', 1), (name + '_hap1', 0), ('HLA-A', 1), (name + '_random', 0)):
		write_bytes('form.fa', text.replace(f'>{name}', f'>{new}', 1).encode())
		p = bloodmap('index', '-r', 'form.fa', '-o', 'form.bloodmap')
		check(f'a sequence named {new}', p.stderr.count('ALT or HLA') == count, p.stderr)


def test_damage():
	"""A file that is not a whole index is refused."""
	whole = read_bytes(data.index)
	bloodmap('index', '--check-index', '-x', data.index)
	check('--check-index accepts a whole index', len(whole) > 0)
	missed = []
	for spot in [*range(0, 128, 5), *(random.randrange(4096, len(whole) - 8192) for _ in range(20))]:
		write_bytes('hurt.bloodmap', whole[:spot] + bytes([whole[spot] ^ 16]) + whole[spot + 1 :])
		if not stops(bloodmap('index', '--check-index', '-x', 'hurt.bloodmap', fails=True)):
			missed.append(spot)
	check('--check-index finds a changed byte', not missed, str(missed))
	p = bloodmap('map', '-x', 'hurt.bloodmap', *data.pair, '-o', 'x.bed', fails=True)
	check('a run finds a changed byte', stops(p, 'damaged between bytes'), last_line(p))
	cases = {
		'cut short': whole[:-5000],
		'of an older version': whole[:8] + struct.pack('<Q', 0) + whole[16:],
		'of a newer version': whole[:8] + struct.pack('<Q', 9) + whole[16:],
		'of another program': b'x' * 5000,
		'with a damaged head': whole[:100] + b'\xff' + whole[101:],
	}
	for name, content in cases.items():
		write_bytes('hurt.bloodmap', content)
		p = bloodmap('map', '-x', 'hurt.bloodmap', *data.pair, '-o', 'x.bed', fails=True)
		check(f'an index {name} is an error', stops(p), last_line(p))
