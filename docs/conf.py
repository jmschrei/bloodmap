"""The settings of Sphinx, https://www.sphinx-doc.org/en/master/usage/configuration.html"""
import os
import re

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'CITATION.cff')) as f:
	release = version = re.search(r'^version: (.+)$', f.read(), re.M)[1]

project = 'bloodmap'
copyright = '2026, Jacob Schreiber'
author = 'Jacob Schreiber'
extensions = ['myst_parser']
exclude_patterns = ['_build']
myst_heading_anchors = 3
highlight_language = 'none'
html_theme = 'sphinx_rtd_theme'
