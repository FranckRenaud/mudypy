# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html
import os
import sys
sys.path.insert(0, os.path.abspath('../..'))
# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'MuDyPy'
copyright = '2024, Franck Renaud and Alexandre Debarbouille'
author = 'Franck Renaud and Alexandre Debarbouille'
release = '2024'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    'sphinx.ext.duration',
    'sphinx.ext.doctest',
    'sphinx.ext.autosummary',
    'sphinx.ext.imgmath',
    'sphinx.ext.autodoc',     # Generates documentation from docstrings
    'sphinx.ext.napoleon',    # Supports NumPy/Google style docstrings
    'sphinx.ext.viewcode',    # Links to source code
]

templates_path = ['_templates']
exclude_patterns = []



# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
# html_theme = 'sphinx_book_theme'
html_static_path = ['_static']

latex_elements = {
    'preamble': r'''
\usepackage[titles]{tocloft}
\cftsetpnumwidth {1.25cm}\cftsetrmarg{1.5cm}
\setlength{\cftchapnumwidth}{0.75cm}
\setlength{\cftsecindent}{\cftchapnumwidth}
\setlength{\cftsecnumwidth}{1.25cm}
\usepackage{amsmath}
\usepackage{amssymb}
\newcommand{\vect}[1]{\underline{{#1}}}
\newcommand{\mat}[1]{\underline{\underline{{#1}}}}
''',
    'sphinxsetup': 'TitleColor=DarkGoldenrod',
    'fncychap': r'\usepackage[Bjornstrup]{fncychap}',
    'printindex': r'\footnotesize\raggedright\printindex',
}
latex_show_urls = 'footnote'

# For imgmath
imgmath_latex_preamble = r'''
\usepackage{amsmath}
\usepackage{amssymb}
\newcommand{\vect}[1]{\underline{{#1}}}
\newcommand{\mat}[1]{\underline{\underline{{#1}}}}
'''

# WARNING : New lines
# For numerotation figures, tables, code block, tab and equations.
numfig = True
numfig_format = {'figure': 'Fig. %s', 'table': 'Tab. %s', 'code-block': 'Code %s'}

math_eqref_format = "Eq. {number}"

# ref to figures (tables, code block and tab) : :numref:`Fig. %s <label>`
# ref to equations : :math:numref:`Eq. %s <label>`