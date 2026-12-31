"""Writes the files of skill/bloodmap/ into src/cli/skill_text.blood, from where they get into the program.

usage: python3 skill/embed.py [--check]

Run it after any change to the skill. --check writes nothing and fails if the source file is not up to date.
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FOLDER = os.path.join(HERE, 'bloodmap')
TARGET = os.path.join(os.path.dirname(HERE), 'src', 'cli', 'skill_text.blood')


def files():
	"""The skill's files, SKILL.md first."""
	inner = sorted(os.listdir(os.path.join(FOLDER, 'references')))
	return ['SKILL.md', *(f'references/{x}' for x in inner if x.endswith('.md'))]


def source():
	"""The text of the source file."""
	out = [
		'/// The skill for coding agents. Written by skill/embed.py from skill/bloodmap/: change it there.',
		'namespace bloodmap',
		'',
		'/// A file of the skill, and its place in the folder.',
		'struct SkillFile { path: str, text: str }',
		'',
		f'const SKILL: [SkillFile; {len(files())}] = [',
	]
	for path in files():
		with open(os.path.join(FOLDER, path), encoding='utf-8') as f:
			text = f.read()
		if '"#' in text:
			sys.exit(f'{path} holds "#, which ends a raw string')
		out.append(f'\tSkillFile {{ path: "{path}", text: r#"{text}"# }},')
	return '\n'.join([*out, ']', ''])


def main():
	new = source()
	if '--check' not in sys.argv:
		with open(TARGET, 'w', encoding='utf-8') as f:
			f.write(new)
		return
	with open(TARGET, encoding='utf-8') as f:
		if f.read() != new:
			sys.exit('src/cli/skill_text.blood is not up to date; run python3 skill/embed.py')


if __name__ == '__main__':
	main()
