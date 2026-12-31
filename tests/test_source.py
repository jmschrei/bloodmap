"""The style of the source code, if it is there."""

import os
import shutil
import subprocess

from common import check

WIDEST = 140
TAB = 4


def ignored(folder, name):
	"""Whether git leaves this folder out; never in a copy of the source without git."""
	command = ['git', '-C', folder, 'check-ignore', '-q', name]
	return bool(shutil.which('git')) and subprocess.run(command, stderr=subprocess.DEVNULL).returncode == 0


def test_style():
	"""Tabs, lines of a readable length, and docstrings instead of comments, but for the text of the skill."""
	top = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
	bad = []
	files = 0
	for folder, inner, names in os.walk(top):
		inner[:] = [x for x in inner if not x.startswith('.') and not ignored(folder, x)]
		for name in names:
			if not name.endswith(('.blood', '.py')) or name == 'skill_text.blood':
				continue
			files += 1
			with open(os.path.join(folder, name)) as f:
				for i, line in enumerate(f, 1):
					line = line.rstrip('\n')
					text = line.strip()
					comment = (
						text.startswith('//') and not text.startswith('///') or text.startswith('#') and name.endswith('.py')
					)
					if (
						comment
						or len(line.expandtabs(TAB)) > WIDEST
						or line != line.rstrip()
						or name.endswith('.py')
						and line.startswith('  ')
					):
						bad.append(f'{name}:{i}')
	check('style of the source code', not bad, f'{len(bad)} lines of {files} files: {" ".join(bad[:40])}')
