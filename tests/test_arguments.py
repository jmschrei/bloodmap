"""What the program refuses, and what it says about options without effect."""

import os
import re
import shutil

from common import PEAK_OPTIONS, bloodmap, check, data, last_line, raw_run, read_bytes, refused, rows, stops, write_rows


def test_same_file():
	"""An output never replaces an input."""
	shutil.copy(data.reads1, '1.fq')
	shutil.copy(data.reads2, '2.fq')
	shutil.copy(data.index, 'own.bloodmap')
	shutil.copy(data.reference, 'own.fa')
	os.symlink('1.fq', 'link.fq')
	os.link('1.fq', 'hard.fq')
	os.mkdir('folder')
	run = ['map', '-x', 'own.bloodmap', '-1', '1.fq', '-2', '2.fq']
	for name, args in (
		('the first reads as output', ['-o', '1.fq']),
		('a link to the reads as output', ['-o', 'link.fq']),
		('another name of the reads as output', ['--qc', 'hard.fq']),
		('the same path written otherwise', ['-o', './folder/../2.fq']),
		('the index as output', ['-o', 'own.bloodmap']),
		('one file for two outputs', ['-o', 'x.new', '--qc', './x.new']),
	):
		refused(name, *run, *args, says='the same file')
	refused('the reference as index', 'index', '-r', 'own.fa', '-o', 'own.fa', says='the same file')
	refused(
		'a file given as both mates',
		*data.mapping,
		'-1',
		'1.fq',
		'-2',
		'link.fq',
		'-o',
		'x.new',
		says='both as first and as second',
	)


def test_bad_values():
	os.mkdir('folder')
	for name, args, says in (
		('an output in a missing folder', ['-o', 'missing/x.bed'], 'its folder must exist'),
		('a second output in a missing folder', ['-o', 'x.new', '--signal', 'missing/x.fw'], 'its folder must exist'),
		('a folder as output', ['-o', 'folder'], 'is a folder'),
		('a BAM file as output', ['-o', 'x.bam'], 'not alignments'),
		('a SAM file as output', ['-o', 'x.sam'], 'not alignments'),
		('a signal of another kind', ['--signal', 'x.bed'], 'a bigWig file (.bw), not .bed'),
		('two signals of one kind', ['--signal', 'x.fw,y.fw'], 'one of each'),
		('two folders for a matrix', [*data.barcodes, '--peak-matrix', 'x,y'], 'one of each'),
		('a matrix as one file', [*data.barcodes, '--peak-matrix', 'x.mtx'], 'into a folder'),
		(
			'one folder for two matrices',
			[*data.barcodes, '--peak-matrix', 'x', '--gene-matrix', 'x', '--tss', 'genes.gtf'],
			'the same file',
		),
		('a matrix to a pipe', [*data.barcodes, '--peak-matrix', '-'], 'pipe'),
		('genes without a file of them', [*data.barcodes, '--gene-matrix', 'x'], 'needs a GTF'),
		('a least enrichment without start sites', [*data.barcodes, '--cell-qc', 'x', '--min-cell-tss', '4'], 'needs --tss'),
		('a folder in a file', ['--outdir', data.reads1 + '/x'], 'cannot make the folder'),
		('a file in place of the folder of a matrix', [*data.barcodes, '--peak-matrix', data.reads1], 'needs a folder'),
		('a matrix folder in a missing folder', [*data.barcodes, '--peak-matrix', 'missing/x'], 'its folder must exist'),
		('a figwig file to a pipe', ['--signal', '-'], 'pipe'),
		('two errors in a barcode', ['--bc-error-threshold', '2', '-o', 'x.new'], 'between 0 and 1'),
		('a wrong shift', ['--shift', '4,x', '-o', 'x.new'], 'whole number'),
		('an unknown option', ['--nonsense', '-o', 'x.new'], 'unknown option'),
		('an option of chromap', ['--preset', 'atac', '-o', 'x.new'], 'unknown option'),
		('a kit without barcodes', ['--chemistry', '10x-atac', '-o', 'x.new'], 'needs barcode files'),
		('an unknown kit', [*data.barcodes, '--chemistry', '10x', '-o', 'x.new'], '10x-atac, 10x-multiome and share-seq'),
		(
			'two places of the barcodes',
			[*data.barcodes, '--chemistry', '10x-atac', '--read-format', 'bc:0:15', '-o', 'x.new'],
			'give one',
		),
		('no output at all', [], ''),
	):
		refused(name, *data.mapping, *data.pair, *args, says=says)


def test_outputs_that_need_more():
	write_rows('over.bed', [('chrA', 10, 20), ('chrA', 19, 30)])
	write_rows('long.bed', [('chrC', 10, 60001)])
	write_rows('nobody.txt', [['ACGT' * 4]])
	for name, args in (
		('a matrix without barcodes', ['--peak-matrix', 'x.fw']),
		('a 10x matrix without barcodes', ['--peak-matrix', 'x']),
		('strands in a bigWig file alone', ['--signal', 'x.bw', '--signal-stranded']),
		('cells without barcodes', ['--cell-signal', 'x.fw']),
		('--exclude alone', ['-o', 'x.bed', '--exclude', 'chrC']),
		('overlapping peaks', ['--use-peaks', 'over.bed', '--qc', 'x.json']),
		('a region behind the end', ['--exclude', 'long.bed', '--signal', 'x.fw']),
		('an unknown sequence', ['--exclude', 'chrQ', '--signal', 'x.fw']),
		('a list of absent cells', [*data.barcodes, '--cell-groups', 'nobody.txt', '--cell-signal', 'x.fw']),
		('groups without a column', [*data.barcodes, '--cell-groups', 'nobody.txt', '--group-signal', 'x.fw']),
	):
		p = bloodmap(*data.mapping, *data.pair, *args, fails=True)
		check(name + ' is an error', stops(p), last_line(p))


def test_one_folder():
	"""--outdir names the files, and they are those of the single options."""
	with open('genes.gtf', 'w') as f:
		f.write('chrA\tx\tgene\t5000\t90000\t.\t+\t.\tgene_id "g1"; gene_name "one";\n')
	common = [*data.mapping, *PEAK_OPTIONS]
	cells = [*common, *data.pair, *data.barcodes, '--tss', 'genes.gtf']
	bloodmap(*cells, '--outdir', 'new/cells/', '--signal', 'own.fw')
	single = ['-o', 'f.tsv.gz', '--call-peaks', 'p.np', '--signal', 's.fw', '--qc', 'q.json', '--cell-qc', 'c.tsv', '--report', 'r.html']
	bloodmap(*cells, *single, '--peak-matrix', 'peaks', '--gene-matrix', 'genes')
	names = {'fragments.tsv.gz': 'f.tsv.gz', 'peaks.narrowPeak': 'p.np', 'qc.json': 'q.json', 'cells.tsv': 'c.tsv', 'report.html': 'r.html'}
	want = sorted([*names, 'fragments.tsv.gz.tbi', 'peak_matrix', 'gene_matrix'])
	check('names in the folder', sorted(os.listdir('new/cells')) == want, str(os.listdir('new/cells')))
	same = [read_bytes('new/cells/' + a) == read_bytes(b) for a, b in names.items()]
	for a, b in (('peak_matrix', 'peaks'), ('gene_matrix', 'genes')):
		same += [read_bytes(f'new/cells/{a}/{x}') == read_bytes(f'{b}/{x}') for x in os.listdir(b)]
	check('files in the folder', all(same) and len(same) == 11 and read_bytes('own.fw') == read_bytes('s.fw'), str(same))
	bloodmap(*common, *data.pair, '--outdir', 'bulk')
	want = ['fragments.bed.gz', 'fragments.bed.gz.tbi', 'peaks.narrowPeak', 'qc.json', 'report.html', 'signal.fw']
	check('a folder without cells', sorted(os.listdir('bulk')) == want)
	bloodmap(*common, *data.single, '--outdir', 'single')
	check('a folder for single reads', 'reads.bed.gz' in os.listdir('single'))
	write_rows('half.bed', rows(data.bulk)[::2])
	bloodmap('peaks', *common[1:], '--fragments', f'a={data.bulk},b=half.bed', '--replicated-peaks', '--outdir', 'two')
	want = sorted([*want[2:], 'sample_counts.tsv', 'sample_signal.fw'])
	check('a folder for replicates', sorted(os.listdir('two')) == want, str(os.listdir('two')))


def test_commands():
	"""Each command takes its own options and names the one that has another."""
	bloodmap('index', '-r', data.reference, '-o', 'new.bloodmap')
	check('bloodmap index', read_bytes('new.bloodmap') == read_bytes(data.index))
	check('--check-index', 'whole' in bloodmap('index', '--check-index', '-x', 'new.bloodmap').stderr)
	bloodmap(*data.mapping, *data.pair, '-o', 'x.bed')
	check('bloodmap map', read_bytes('x.bed') == read_bytes(data.bulk))
	p = bloodmap('map', '-x', data.index, *data.pair, '-o', 'x.bed')
	check('threads without -t', f'using {min(8, len(os.sched_getaffinity(0)))} threads' in p.stderr, p.stderr)
	version = [bloodmap(*x, '--version').stdout for x in ([], ['map'])]
	check('the version', version[0] == version[1] != '', str(version))
	for name, args, says in (
		('an unknown command', ['align', '-o', 'x.new'], 'unknown command'),
		('reads for an index', ['index', '-r', data.reference, *data.single, '-o', 'x.new'], 'option of bloodmap map'),
		('fragments to map', [*data.mapping, '--fragments', data.bulk, '-o', 'x.new'], 'option of bloodmap peaks'),
		('no command', ['-r', data.reference, '-o', 'x.new'], 'no command given'),
		('a reference to map to', [*data.mapping, *data.pair, '-r', data.reference, '-o', 'x.new'], 'option of bloodmap index'),
		('peaks without fragments', ['peaks', *data.settings, '--qc', 'x.new'], 'no fragment files'),
	):
		refused(name, *args, says=says)


def test_fragments_alone():
	write_rows('g.tsv', [[data.cells[0], 'A'], [data.cells[1], 'B']])
	for name, args in (
		('reads beside replicates', [*data.pair, '--call-peaks', 'x.np']),
		('fragments of replicates', ['-o', 'x.bed']),
		('replicates without an output', ['--replicated-peaks']),
		('replicates without peaks', ['--replicated-peaks', '--signal', 'x.fw']),
		('replicates and peaks of groups', ['--replicated-peaks', '--group-peaks', 'x', '--qc', 'q']),
		('replicates and groups', ['--replicated-peaks', '--cell-groups', 'g.tsv', '--call-peaks', 'x.np']),
		('names for some files', ['--fragments', f'a={data.by_cell}', '--qc', 'q']),
		('a name with a space', ['--fragments', f'a b={data.by_cell}', '--qc', 'q']),
		('a replicate given twice', ['--fragments', data.bulk, '--call-peaks', 'x.np']),
	):
		refused(name, 'peaks', '-x', data.index, '--fragments', data.bulk, *args)


def test_options_without_effect():
	idle = {
		'peak-pvalue': '0.01',
		'tile-size': '200',
		'bc-error-threshold': '0',
		'adapter': 'ACGTACGTACGT',
	}
	args = [x for name, value in idle.items() for x in ('--' + name, value)]
	p = bloodmap(*data.mapping, *data.pair, '-o', 'x.bed', *args, '--tile-size', '300')
	named = all(p.stderr.count(f'--{x} has no effect') == 1 for x in idle)
	check('options without effect are named', named and read_bytes('x.bed') == read_bytes(data.bulk), p.stderr)


def test_no_arguments():
	p = raw_run()
	check('no arguments give the overview', p.returncode == 1 and p.stdout == b'' and b'bloodmap index' in p.stderr, p.stderr.decode())


def test_help():
	"""The program knows every option that its help names, and every option of the README and docs/."""
	listed = set()
	for x in ('index', 'map', 'peaks'):
		listed |= set(re.findall(r'^  (?:-\w, |    )--([\w-]+)', bloodmap(x, '--help').stdout, re.M))
	p = bloodmap('--help')
	check('the short help', all(f'bloodmap {x} ' in p.stdout for x in ('index', 'map', 'peaks', 'skill')) and len(p.stdout) < 3000)
	root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
	blocks, broken = [], []
	for page in ['README.md'] + [f'docs/{x}' for x in sorted(os.listdir(f'{root}/docs')) if x.endswith('.md')]:
		with open(f'{root}/{page}') as f:
			text = f.read()
		blocks += re.findall(r'bloodmap [^`\n]*', text.replace('\\\n', ' '))
		for x in re.findall(r'\]\((?!http|#)([^)#]+)', text):
			if not os.path.exists(os.path.join(root, os.path.dirname(page), x)):
				broken.append(f'{page}: {x}')
	check('the links between the pages', not broken, str(broken))
	used = {x for line in blocks if not line.startswith('bloodmap skill') for x in re.findall(r' --([\w-]+)', line)}
	unknown = [x for x in sorted(listed) if 'unknown option' in raw_run('map', '--' + x).stderr.decode()]
	check('every option in the help is known', len(listed) > 50 and not unknown, f'{len(listed)} listed, unknown: {unknown}')
	check('the help has every option of the README and docs/', used and used <= listed | {'threads'}, str(used - listed))
