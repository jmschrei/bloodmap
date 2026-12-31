"""Builds a release into dist/: an archive for GitHub, a wheel for PyPI, and their checksums. Nothing is uploaded.

usage: python3 release.py

Needs what a build needs, and musl-tools. The program is static, so that it runs on any Linux, and made for x86-64-v2, which CPUs have
since about 2009. The files hold no times, so the same compiler gives the same bytes.
"""

import base64
import gzip
import hashlib
import io
import os
import re
import shutil
import subprocess
import tarfile
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TARGET, CPU = 'x86_64-unknown-linux-musl', 'x86-64-v2'
TAG = 'py3-none-manylinux2014_x86_64.manylinux_2_17_x86_64.musllinux_1_1_x86_64'
MUSL_NOTICE = ('/usr/share/doc/musl/copyright', '/usr/share/doc/musl-dev/copyright')
SUMMARY = 'Maps ATAC-seq and single-cell ATAC-seq reads to fragments, peaks and signal'


def read(path):
	with open(os.path.join(HERE, path), 'rb') as f:
		return f.read()


def version():
	"""The version, which three files name."""
	found = [re.search(p, read(f).decode()).group(1) for f, p in (
		('src/main.blood', r'const VERSION: str = "(.+)"'), ('package.blood', r'version: "(.+)"'), ('CITATION.cff', r'\nversion: (.+)'))]
	if len(set(found)) != 1 or f'\n## {found[0]}\n' not in read('CHANGELOG.md').decode():
		raise SystemExit(f'release.py: src/main.blood, package.blood, CITATION.cff and CHANGELOG.md name different versions: {found}')
	return found[0]


def check_pages(pages):
	"""Stops if a page still has a word that stands for text to come, or a table that was not filled in."""
	for x in pages:
		text = read(x).decode()
		if re.search(r'\b(SPEEDTEXT|SPEEDNOTE|ACCTEXT|TODO)\b|<!-- \w+ -->\s*<!-- end -->', text):
			raise SystemExit(f'release.py: {x} is not finished')


def licenses():
	"""The notices that go with the program, by file name."""
	blood = os.path.dirname(os.path.realpath(shutil.which('blood')))
	musl = next(p for p in MUSL_NOTICE if os.path.exists(p))
	return {x: read(x) for x in ('LICENSE', 'THIRD-PARTY-NOTICES.md')} | {f'licenses/blood-{x}': read(f'{blood}/{x}')
		for x in ('LICENSE', 'THIRD-PARTY-NOTICES.md', 'UNICODE-LICENSE.txt')} | {'licenses/musl-COPYRIGHT': read(musl)}


def archive(path, folder, files):
	"""Writes files, as (content, mode) by name, to a .tar.gz."""
	raw = io.BytesIO()
	with tarfile.open(fileobj=raw, mode='w', format=tarfile.USTAR_FORMAT) as t:
		for name, (data, mode) in files.items():
			x = tarfile.TarInfo(f'{folder}/{name}')
			x.size, x.mode = len(data), mode
			t.addfile(x, io.BytesIO(data))
	with open(path, 'wb') as f, gzip.GzipFile(filename='', fileobj=f, mode='wb', compresslevel=9, mtime=0) as z:
		z.write(raw.getvalue())


def wheel(path, v, program, notices):
	"""Writes a wheel that puts the program beside python, as a script. Links of the README to files get full addresses, for PyPI."""
	info = f'bloodmap-{v}.dist-info'
	readme = read('README.md').decode()
	pages = f'https://github.com/jmschrei/bloodmap/blob/v{v}/'
	readme = re.sub(r'\]\((?!https?://|#)([^)]+)\)', rf']({pages}\1)', readme)
	meta = f'''Metadata-Version: 2.4
Name: bloodmap
Version: {v}
Summary: {SUMMARY}
Author: Jacob Schreiber
License-Expression: MIT AND BSD-3-Clause
''' + ''.join(f'License-File: {x}\n' for x in notices) + f'''Project-URL: Source, https://github.com/jmschrei/bloodmap
Project-URL: Documentation, https://bloodmap.readthedocs.io
Project-URL: Changelog, https://github.com/jmschrei/bloodmap/blob/v{v}/CHANGELOG.md
Keywords: ATAC-seq,scATAC-seq,genomics,read mapping,peak calling
Classifier: Development Status :: 4 - Beta
Classifier: Intended Audience :: Science/Research
Classifier: Operating System :: POSIX :: Linux
Classifier: Topic :: Scientific/Engineering :: Bio-Informatics
Requires-Python: >=3.8
Description-Content-Type: text/markdown

{readme}'''
	files = {f'bloodmap-{v}.data/scripts/bloodmap': (program, 0o755), f'{info}/METADATA': (meta.encode(), 0o644),
		f'{info}/WHEEL': (('Wheel-Version: 1.0\nGenerator: release.py\nRoot-Is-Purelib: false\n' + ''.join(
			f'Tag: py3-none-{p}\n' for p in TAG.split('-')[2].split('.'))).encode(), 0o644)}
	files |= {f'{info}/licenses/{name}': (data, 0o644) for name, data in notices.items()}
	record = ''.join(f'{name},sha256={base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()},{len(data)}\n'
		for name, (data, _) in files.items()) + f'{info}/RECORD,,\n'
	files[f'{info}/RECORD'] = (record.encode(), 0o644)
	with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED, compresslevel=9) as z:
		for name, (data, mode) in files.items():
			x = zipfile.ZipInfo(name)
			x.external_attr, x.compress_type = (0o100000 | mode) << 16, zipfile.ZIP_DEFLATED
			z.writestr(x, data)


def main():
	v, dist = version(), os.path.join(HERE, 'dist')
	subprocess.run(['python3', 'skill/embed.py', '--check'], cwd=HERE, check=True)
	shutil.rmtree(dist, ignore_errors=True)
	os.makedirs(dist)
	built = os.path.join(dist, 'bloodmap')
	subprocess.run(['blood', 'build', 'bloodmap.main', '-o', built, '--target', TARGET], cwd=HERE, env={**os.environ, 'BLOOD_CPU': CPU},
		check=True)
	if subprocess.run([built, '--version'], capture_output=True, text=True, check=True).stdout.strip() != v:
		raise SystemExit('release.py: the program names another version')
	program, notices = read(built), licenses()
	name = f'bloodmap-{v}-linux-x86_64'
	pages = ['README.md', 'CHANGELOG.md', 'CITATION.cff'] + [f'docs/{x}' for x in sorted(os.listdir(os.path.join(HERE, 'docs')))
		if x.endswith('.md') and x not in ('index.md', 'whats_new.md')]
	check_pages(pages)
	files = {'bloodmap': (program, 0o755), 'install.sh': (read('install.sh'), 0o755)}
	files |= {x: (read(x), 0o644) for x in pages} | {x: (data, 0o644) for x, data in notices.items()}
	archive(os.path.join(dist, name + '.tar.gz'), name, files)
	wheel(os.path.join(dist, f'bloodmap-{v}-{TAG}.whl'), v, program, notices)
	with open(os.path.join(dist, 'SHA256SUMS'), 'w') as f:
		for x in sorted(os.listdir(dist)):
			if x.startswith('bloodmap-'):
				f.write(f'{hashlib.sha256(read(os.path.join(dist, x))).hexdigest()}  {x}\n')
	print(*sorted(os.listdir(dist)), sep='\n')


if __name__ == '__main__':
	main()
