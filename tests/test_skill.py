"""The skill for coding agents: printing and installing it, and whether what it says is true of the program."""

import gzip
import os
import re
import shlex
import shutil
import subprocess
import sys

from common import bloodmap, check, data, raw_run, read_bytes, refused, write_genome, write_reads, write_rows

TOP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FOLDER = os.path.join(TOP, 'skill', 'bloodmap')
OTHERS = set(
	'--preset --Tn5-shift --trim-adapters --remove-pcr-duplicates --remove-pcr-duplicates-at-cell-level --low-mem --BED --summary'
	' --remove-pcr-duplicates-at-bulk-level --SAM --TagAlign --pairs --split-alignment --nomodel --extsize --keep-dup'.split()
)
"""Options of chromap and MACS3 that the skill names."""


def text(path):
	with open(path, encoding='utf-8') as f:
		return f.read()


def skill_files():
	inner = sorted(os.listdir(os.path.join(FOLDER, 'references')))
	return ['SKILL.md', *(f'references/{x}' for x in inner)]


def examples(name):
	"""The bloodmap commands in the shell examples of a file."""
	blocks = re.findall(r'```bash\n(.*?)```', text(os.path.join(FOLDER, name)), re.DOTALL)
	return [shlex.split(x) for block in blocks for x in block.replace('\\\n', ' ').strip().split('\n')]


def home(name, **more):
	"""The environment of a user with an empty home folder, who may be an agent."""
	os.mkdir(name)
	kept = {k: v for k, v in os.environ.items() if k not in ('CLAUDECODE', 'CLAUDE_CONFIG_DIR')}
	return kept | {'HOME': os.path.abspath(name)} | more


def test_text_in_the_program():
	p = subprocess.run([sys.executable, os.path.join(TOP, 'skill', 'embed.py'), '--check'], capture_output=True, text=True)
	check('the program holds the present skill', p.returncode == 0, p.stderr)
	for name in skill_files():
		topic = [] if name == 'SKILL.md' else [os.path.basename(name)[:-3]]
		check(f'bloodmap skill prints {name}', raw_run('skill', *topic).stdout == read_bytes(os.path.join(FOLDER, name)))
	refused('a topic that is missing', 'skill', 'nothing', says='there are encode, ')


def test_installation():
	env = home('home')
	p = bloodmap('skill', '--install', env=env)
	at = 'home/.claude/skills/bloodmap'
	same = all(read_bytes(f'{at}/{x}') == read_bytes(os.path.join(FOLDER, x)) for x in skill_files())
	check('the skill is installed for Claude Code', same and 'for Claude Code in' in p.stderr, p.stderr)
	bloodmap('skill', '--install', env=home('moved', CLAUDE_CONFIG_DIR=os.path.abspath('config')))
	check('the skill follows CLAUDE_CONFIG_DIR', os.path.exists('config/skills/bloodmap/SKILL.md') and not os.listdir('moved'))
	bloodmap('skill', '--install', '--to', 'any')
	check('the skill goes into any folder', os.path.exists('any/bloodmap/references/shift.md'))

	run = [*data.mapping, *data.pair, '-o', 'x.bed']
	agent = env | {'CLAUDECODE': '1'}
	check('no note on a skill that is current', 'skill' not in bloodmap(*run, env=agent).stderr)
	with open(f'{at}/SKILL.md', 'a') as f:
		f.write('older\n')
	check('a note to agents on an old skill', 'replace it with: bloodmap skill --install' in bloodmap(*run, env=agent).stderr)
	check('no such note to others', 'skill' not in bloodmap(*run, env=env).stderr)
	check('nothing is installed by itself', 'skill' not in bloodmap(*run, env=home('bare', CLAUDECODE='1')).stderr)
	check('a run leaves the home folder alone', not os.listdir('bare'))


def test_install_script():
	os.mkdir('release')
	shutil.copy(os.path.join(TOP, 'install.sh'), 'release')
	shutil.copy(data.binary, 'release/bloodmap')
	for name, more, skill in (('plain', [], False), ('with_skill', ['--skill'], True)):
		p = subprocess.run(['sh', 'release/install.sh', *more], capture_output=True, text=True, env=home(name))
		good = p.returncode == 0 and os.access(f'{name}/.local/bin/bloodmap', os.X_OK)
		check(f'install.sh, {name}', good and os.path.exists(f'{name}/.claude/skills/bloodmap/SKILL.md') == skill, p.stderr)
	p = subprocess.run(['sh', 'release/install.sh', '--prefix', 'there'], capture_output=True, text=True, env=home('unused'))
	check('install.sh --prefix', os.path.exists('there/bin/bloodmap') and not os.listdir('unused'), p.stderr)
	p = subprocess.run(['sh', 'release/install.sh', '--other'], capture_output=True, text=True, env=home('unused2'))
	check('install.sh refuses an unknown option', p.returncode == 1 and not os.listdir('unused2'))


def test_options_and_messages():
	known = set()
	for command in ('index', 'map', 'peaks', 'skill'):
		known |= set(re.findall(r'--[\w-]+', bloodmap(command, '--help').stdout))
	for name in skill_files():
		named = set(re.findall(r'(?<![\w-])--[A-Za-z][\w-]*', text(os.path.join(FOLDER, name))))
		check(f'options named in {name} exist', named <= known | OTHERS, named - known - OTHERS)
		files = set(re.findall(r'`(references/[\w-]+\.md)`', text(os.path.join(FOLDER, name))))
		check(f'files named in {name} exist', files <= set(skill_files()), files - set(skill_files()))
	source = ''
	for folder, _, names in os.walk(TOP):
		for name in names:
			if name.endswith('.blood') and not name.endswith('_tests.blood') and name != 'skill_text.blood':
				source += text(os.path.join(folder, name))
	source = ' '.join(source.split())
	messages = re.findall(r'^\| `([^`]+)`', text(os.path.join(FOLDER, 'references/errors.md')), re.MULTILINE)
	lost = [x for x in messages if x not in source and x != 'unknown option --preset']
	check('messages in the skill are those of the program', len(messages) > 20 and not lost, lost)


def test_examples():
	"""Runs the examples of the skill, in files with the names they use. The limits fit the small genome."""
	genome = {n.replace('chrA', 'chr1').replace('chrB', 'chr2').replace('chrC', 'chrUn_1'): s for n, s in data.genome.items()}
	write_genome('ref.fa', genome)
	gene = '.\tgene\t{}\t{}\t.\t+\t.\tgene_id "{}"; gene_name "{}"; gene_type "protein_coding";\n'
	with gzip.open('genes.gtf.gz', 'wt') as f:
		f.writelines('chr1\t' + gene.format(x, x + 5000, f'G{x}', f'N{x}') for x in range(5000, 300000, 20000))
	for name, lines in (('blacklist.bed.gz', [('chr1', 100, 900)]), ('tss.bed.gz', [('chr1', 5000, 5001, 'a', 0, '+')])):
		with gzip.open(name, 'wt') as f:
			f.writelines('\t'.join(map(str, x)) + '\n' for x in lines)
	write_rows('peaks.bed', [('chr1', x, x + 1000) for x in range(1000, 300000, 10000)])
	write_rows('clusters.tsv', [(x, f'c{i % 2}') for i, x in enumerate(data.cells)])
	write_rows('barcodes.txt', [(x,) for x in data.cells])

	def reads(**files):
		for name, content in files.items():
			write_reads(f'{name}.fq.gz', content)

	small = ['--peak-pvalue', '0.05', '--genome-size', '650000']
	for name in ('index', 'map', 'single-cell', 'peaks', 'encode'):
		if name == 'map':
			reads(R1=data.one, R2=data.two)
		if name == 'single-cell':
			reads(R1=data.one, R2=data.codes, R3=data.two)
		if name == 'encode':
			reads(R1=data.one, R2=data.two)
		found = examples(f'references/{name}.md')
		check(f'{name}.md has examples', found)
		for args in found:
			cells = '--fragments' in args and 'fragments.tsv.gz' in args or '-b' in args
			more = [] if args[1] == 'index' else [*small, *(['--min-cell-fragments', '5'] if cells else [])]
			p = raw_run(*args[1:], *more)
			check('example: ' + ' '.join(args)[:110], args[0] == 'bloodmap' and p.returncode == 0, p.stderr.decode()[-300:])
			if name == 'single-cell':
				shutil.copy('sample/fragments.tsv.gz', '.')
			if '--call-peaks' in args and 'rep1.narrowPeak' in args:
				shutil.copy('rep1.bed.gz', 'rep2.bed.gz')
		if name == 'map':
			for copy in ('a.bed.gz', 'b.bed.gz'):
				shutil.copy('sample/fragments.bed.gz', copy)
