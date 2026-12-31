"""How many fragments two fragment files share, such as those of bloodmap and chromap for the same reads.

usage: python3 tests/compare.py A.bed B.bed [--names chromap,bloodmap]

A fragment is its sequence, start, end and, if the files have them, barcode. Both files may be compressed, and must have their
sequences in the same order, as both programs write them. For chromap to give fragments that can be compared, run it with
`--preset atac` and the same reads and reference.
"""

import argparse
import gzip
from collections import Counter
from itertools import groupby, zip_longest


def by_sequence(path, columns):
	"""Yields the name of each sequence and a count of its fragments."""
	opener = gzip.open if path.endswith('.gz') else open
	with opener(path, 'rt') as f:
		for name, lines in groupby(f, lambda x: x.partition('\t')[0]):
			yield name, Counter(tuple(x.rstrip('\n').split('\t')[1:columns]) for x in lines)


def has_barcodes(path):
	"""Whether the fourth column holds barcodes. Files of bulk data have an N there."""
	opener = gzip.open if path.endswith('.gz') else open
	with opener(path, 'rt') as f:
		fields = f.readline().rstrip('\n').split('\t')
	return len(fields) > 3 and fields[3] != 'N'


def main():
	parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.add_argument('files', nargs=2, metavar='FILE')
	parser.add_argument('--names', default='first,second')
	args = parser.parse_args()
	names = args.names.split(',')
	columns = 4 if all(has_barcodes(x) for x in args.files) else 3
	left, right = (by_sequence(x, columns) for x in args.files)
	totals = [0, 0]
	both = 0
	waiting = ({}, {})
	for parts in zip_longest(left, right):
		for side, part in enumerate(parts):
			if part is None:
				continue
			name, count = part
			totals[side] += count.total()
			if name in waiting[1 - side]:
				both += (count & waiting[1 - side].pop(name)).total()
			else:
				waiting[side][name] = count
	for name, other, total in zip(names, reversed(names), totals):
		print(f'{name}: {total} fragments, {100 * both / max(total, 1):.2f}% of them also in {other}')


if __name__ == '__main__':
	main()
