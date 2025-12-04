# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html
import os
import sys
import importlib.metadata
from docutils import nodes
from docutils.parsers.rst import roles

sys.path.insert(0, os.path.abspath('../..'))
sys.path.insert(0, os.path.abspath('.'))

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'MuDyPy'
copyright = 'Franck Renaud'
author = 'Franck Renaud'
version = importlib.metadata.version("mudypy")

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    'sphinx.ext.duration',
    'sphinx.ext.doctest',
    'sphinx.ext.autosummary',
    # 'sphinx.ext.imgmath',     # Pour générer les équations en Latex puis convertie en image dans le html
    'sphinx.ext.autodoc',     # Generates documentation from docstrings
    'sphinx.ext.napoleon',    # Supports NumPy/Google style docstrings
    'sphinx.ext.viewcode',    # Links to source code
    'sphinx.ext.mathjax',     # math pour HTML
    # 'sphinx_mdinclude'        # Pour inclure des fichiers markdown dans la doc
]

templates_path = ['_templates']
exclude_patterns = []

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
# html_theme = 'classic'
# html_theme = 'alabaster'
# html_theme = 'bizstyle'
html_static_path = ['_static']
html_css_files = ["custom.css"]
# html_js_files = ['js/mathjax-config.js',]
# Active la numérotation des sections dans les titres HTML
html_theme_options = {
    "navigation_with_keys": True,  # dépend du thème, optionnelle
}


# -----------------------------------------------------------------------------------
# Macro pour définir la couleur la taille de police et si le texte est en gras ou non
# -----------------------------------------------------------------------------------

class Struct:
    def __init__(self):
        pass


# gris
gris = Struct()
gris.r = 133; gris.g = 133; gris.b = 133
# noir
noir = Struct()
noir.r = 0; noir.g = 0; noir.b = 0
# magenta
magenta = Struct()
magenta.r = 140; magenta.g = 51; magenta.b = 182
# bleu
bleu = Struct()
bleu.r = 5; bleu.g = 23; bleu.b = 232
# bleu
cyan = Struct()
cyan.r = 61; cyan.g = 138; cyan.b = 176
# vert
vert = Struct()
vert.r = 64; vert.g = 144; vert.b = 40
# orange
orange = Struct()
orange.r = 200; orange.g = 135; orange.b = 46
# rouge
rouge = Struct()
rouge.r = 255; rouge.g = 0; rouge.b = 0

# Couleur


def make_colored_role(r=0, g=0, b=0, weight="normal", size="100%", name_latex=None, base_font_size_pt=12):
    def role(name, rawtext, text, lineno, inliner, options={}, content=[]):
        # Calcul de la taille pour HTML
        color = f"rgb({r},{g},{b})"
        # Style HTML : couleur, gras et taille de police
        style = f"color:{color}; font-weight:{weight}; font-size:{size};"
        html = f'<span style="{style}">{text}</span>'
        html_node = nodes.raw('', html, format='html')

        # En LaTeX, on utilise \textcolor pour la couleur, \textbf pour le gras, et \fontsize pour la taille
        latex_color_name = name_latex or name  # Utiliser name_latex s'il est donné, sinon le nom du rôle
        latex_text = text

        if weight == "bold":
            latex_text = rf'\textbf{{{latex_text}}}'  # Appliquer le gras

        # Si la taille est en pourcentage ou différente de 16px, on la convertit en points pour LaTeX
        if "%" in size:
            percent = float(size.strip('%')) / 100
            latex_size_pt = base_font_size_pt * percent
        else:
            latex_size_pt = int(size[:-2])  # Extraire la valeur en pixels et la convertir en pt

        # Appliquer la taille de police en LaTeX
        latex_text = rf'\fontsize{{{latex_size_pt}}}{{{latex_size_pt*1.2}}}\selectfont {latex_text}'  # LaTeX ajuste la taille de la police

        # Gestion du gras et de la taille de police en LaTeX
        latex_text = rf'\textcolor{{{latex_color_name}}}{{{latex_text}}}'
        latex_node = nodes.raw('', latex_text, format='latex')

        return [html_node, latex_node], []
    return role


def setup(app):

    # app.add_js_file("js/mathjax-config.js", priority=800)  # plus prioritaire que MathJax
    # app.add_js_file("https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js", priority=900)

    roles.register_local_role('gris', make_colored_role(r=gris.r, g=gris.g, b=gris.b, name_latex="gris"))
    roles.register_local_role('gris_b', make_colored_role(r=gris.r, g=gris.g, b=gris.b, weight="bold", name_latex="gris"))

    roles.register_local_role('magenta', make_colored_role(r=magenta.r, g=magenta.g, b=magenta.b, name_latex="magenta"))
    roles.register_local_role('magenta_b', make_colored_role(r=magenta.r, g=magenta.g, b=magenta.b, weight="bold", name_latex="magenta"))

    roles.register_local_role('bleu', make_colored_role(r=bleu.r, g=bleu.g, b=bleu.b, name_latex="bleu"))
    roles.register_local_role('bleu_b', make_colored_role(r=bleu.r, g=bleu.g, b=bleu.b, weight="bold", name_latex="bleu"))

    roles.register_local_role('cyan', make_colored_role(r=bleu.r, g=bleu.g, b=bleu.b, name_latex="cyan"))
    roles.register_local_role('cyan_b', make_colored_role(r=bleu.r, g=bleu.g, b=bleu.b, weight="bold", name_latex="cyan"))

    roles.register_local_role('vert', make_colored_role(r=vert.r, g=vert.g, b=vert.b, name_latex="vert"))
    roles.register_local_role('vert_b', make_colored_role(r=vert.r, g=vert.g, b=vert.b, weight="bold", name_latex="vert"))

    roles.register_local_role('orange', make_colored_role(r=orange.r, g=orange.g, b=orange.b, name_latex="orange"))
    roles.register_local_role('orange_b', make_colored_role(r=orange.r, g=orange.g, b=orange.b, weight="bold", name_latex="orange"))

    roles.register_local_role('rouge_h', make_colored_role(r=rouge.r, g=rouge.g, b=rouge.b, weight="bold", size="150%", name_latex="rouge"))
    
    roles.register_local_role('noir', make_colored_role(r=noir.r, g=noir.g, b=noir.b, name_latex="noir"))
    roles.register_local_role('noir_b', make_colored_role(r=noir.r, g=noir.g, b=noir.b, weight="bold", name_latex="noir"))


# def rgb_to_hex(coul):
    # return f'#{coul.r:02x}{coul.g:02x}{coul.b:02x}'

def couleur_mathjax(coul):
    return "\\textcolor[RGB]{{{}, {}, {}}}{{#1}}".format(coul.r, coul.g, coul.b)

# -----------------------------------------------------------------------------------


# Pour que les mathématiques HTML comprennent les macros
mathjax3_config = {
    "tex": {
        "macros": {
            "vect": ["\\underline{#1}", 1],
            "mat": ["\\underline{\\underline{#1}}", 1],
            # Couleurs
            "tgris": [couleur_mathjax(gris), 1],
            "tmagenta": [couleur_mathjax(magenta), 1],
            "tbleu": [couleur_mathjax(bleu), 1],
            "tcyan": [couleur_mathjax(cyan), 1],
            "tvert": [couleur_mathjax(vert), 1],
            "torange": [couleur_mathjax(orange), 1],
            "trouge": [couleur_mathjax(rouge), 1],
            "tnoir": [couleur_mathjax(noir), 1],
            # Origines
            "OriO": ["\\tmagenta{O}", 0],
            "OriV": ["\\tnoir{V}", 0],
            "OriL": ["\\tbleu{L}", 0],
            "OriG": ["\\tvert{G}", 0],
            "OriJ": ["\\torange{J}", 0],
            # Vecteurs X
            "XO": ["\\tmagenta{\\vect{X}_O}", 0],
            "XV": ["\\tnoir{\\vect{X}_V}", 0],
            "XL": ["\\tbleu{\\vect{X}_L}", 0],
            "XG": ["\\tvert{\\vect{X}_G}", 0],
            "XJ": ["\\torange{\\vect{X}_J}", 0],
            # Vecteurs Y
            "YO": ["\\tmagenta{\\vect{Y}_O}", 0],
            "YV": ["\\tnoir{\\vect{Y}_V}", 0],
            "YL": ["\\tbleu{\\vect{Y}_L}", 0],
            "YG": ["\\tvert{\\vect{Y}_G}", 0],
            "YJ": ["\\torange{\\vect{Y}_J}", 0],
            # Vecteurs Z
            "ZO": ["\\tmagenta{\\vect{Z}_O}", 0],
            "ZV": ["\\tnoir{\\vect{Z}_V}", 0],
            "ZL": ["\\tbleu{\\vect{Z}_L}", 0],
            "ZG": ["\\tvert{\\vect{Z}_G}", 0],
            "ZJ": ["\\torange{\\vect{Z}_J}", 0],
            # Bases
            "BaseO": ["\\tmagenta{\\mathscr{B}_O}", 0],
            "BaseV": ["\\tnoir{\\mathscr{B}_V}", 0],
            "BaseL": ["\\tbleu{\\mathscr{B}_L}", 0],
            "BaseG": ["\\tvert{\\mathscr{B}_G}", 0],
            "BaseJ": ["\\torange{\\mathscr{B}_J}", 0],
            # Repères
            "RepO": ["\\tmagenta{\\mathscr{R}_O}", 0],
            "RepV": ["\\tnoir{\\mathscr{R}_V}", 0],
            "RepL": ["\\tbleu{\\mathscr{R}_L}", 0],
            "RepG": ["\\tvert{\\mathscr{R}_G}", 0],
            "RepJ": ["\\torange{\\mathscr{R}_J}", 0]
        }
    }
}

preambule_latex_1 = r'''
\usepackage[titles]{tocloft}
\cftsetpnumwidth {1.25cm}\cftsetrmarg{1.5cm}
\setlength{\cftchapnumwidth}{0.75cm}
\setlength{\cftsecindent}{\cftchapnumwidth}
\setlength{\cftsecnumwidth}{1.25cm}
'''
preambule_latex_2 = r'''
\usepackage{amsmath}
\usepackage{amssymb}
\usepackage{mathrsfs}
\usepackage{xcolor}
%\usepackage{tabularx}

%\let\tabulary\tabularx
%\let\endtabulary\endtabularx

\newcommand{\vect}[1]{\underline{{#1}}}
\newcommand{\mat}[1]{\underline{\underline{{#1}}}}'''

couleur_latex = fr'''
\definecolor{{gris}}{{rgb}}{{{gris.r/255}, {gris.g/255}, {gris.b/255}}}
\definecolor{{magenta}}{{rgb}}{{{magenta.r/255}, {magenta.g/255}, {magenta.b/255}}}
\definecolor{{bleu}}{{rgb}}{{{bleu.r/255}, {bleu.g/255}, {bleu.b/255}}}
\definecolor{{cyan}}{{rgb}}{{{cyan.r/255}, {cyan.g/255}, {cyan.b/255}}}
\definecolor{{vert}}{{rgb}}{{{vert.r/255}, {vert.g/255}, {vert.b/255}}}
\definecolor{{orange}}{{rgb}}{{{orange.r/255}, {orange.g/255}, {orange.b/255}}}
\definecolor{{rouge}}{{rgb}}{{{rouge.r/255}, {rouge.g/255}, {rouge.b/255}}}
\definecolor{{noir}}{{rgb}}{{{noir.r/255}, {noir.g/255}, {noir.b/255}}}
'''

couleur_latex += r'''
\newcommand{\tgris}[1]{\textcolor{gris}{#1}}
\newcommand{\tmagenta}[1]{\textcolor{magenta}{#1}}
\newcommand{\tbleu}[1]{\textcolor{bleu}{#1}}
\newcommand{\tcyan}[1]{\textcolor{cyan}{#1}}
\newcommand{\tvert}[1]{\textcolor{vert}{#1}}
\newcommand{\torange}[1]{\textcolor{orange}{#1}}
\newcommand{\trouge}[1]{\textcolor{rouge}{#1}}
\newcommand{\tnoir}[1]{\textcolor{noir}{#1}}
'''

couleur_latex += r'''
% Origines
\newcommand{\OriO}[0]{{\tmagenta{O}}}
\newcommand{\OriV}[0]{{\tnoir{V}}}
\newcommand{\OriL}[0]{{\tbleu{L}}}
\newcommand{\OriG}[0]{{\tvert{G}}}
\newcommand{\OriJ}[0]{{\torange{J}}}
% Vecteurs X
\newcommand{\XO}[0]{{\tmagenta{\vect{X}_O}}}
\newcommand{\XV}[0]{{\tnoir{\vect{X}_V}}}
\newcommand{\XL}[0]{{\tbleu{\vect{X}_L}}}
\newcommand{\XG}[0]{{\tvert{\vect{X}_G}}}
\newcommand{\XJ}[0]{{\torange{\vect{X}_J}}}
% Vecteurs Y
\newcommand{\YO}[0]{{\tmagenta{\vect{Y}_O}}}
\newcommand{\YV}[0]{{\tnoir{\vect{Y}_V}}}
\newcommand{\YL}[0]{{\tbleu{\vect{Y}_L}}}
\newcommand{\YG}[0]{{\tvert{\vect{Y}_G}}}
\newcommand{\YJ}[0]{{\torange{\vect{Y}_J}}}
% Vecteurs Z
\newcommand{\ZO}[0]{{\tmagenta{\vect{Z}_O}}}
\newcommand{\ZV}[0]{{\tnoir{\vect{Z}_V}}}
\newcommand{\ZL}[0]{{\tbleu{\vect{Z}_L}}}
\newcommand{\ZG}[0]{{\tvert{\vect{Z}_G}}}
\newcommand{\ZJ}[0]{{\torange{\vect{Z}_J}}}
% Bases
\newcommand{\BaseO}[0]{{\tmagenta{\mathscr{B}_O}}}
\newcommand{\BaseV}[0]{{\tnoir{\mathscr{B}_V}}}
\newcommand{\BaseL}[0]{{\tbleu{\mathscr{B}_L}}}
\newcommand{\BaseG}[0]{{\tvert{\mathscr{B}_G}}}
\newcommand{\BaseJ}[0]{{\torange{\mathscr{B}_J}}}
% Repères
\newcommand{\RepO}[0]{{\tmagenta{\mathscr{R}_O}}}
\newcommand{\RepV}[0]{{\tnoir{\mathscr{R}_V}}}
\newcommand{\RepL}[0]{{\tbleu{\mathscr{R}_L}}}
\newcommand{\RepG}[0]{{\tvert{\mathscr{R}_G}}}
\newcommand{\RepJ}[0]{{\torange{\mathscr{R}_J}}}
'''

latex_elements = {
    'preamble': preambule_latex_1 + preambule_latex_2 + couleur_latex,
    'fncychap': r'\usepackage[Bjornstrup]{fncychap}',
    'printindex': r'\footnotesize\raggedright\printindex',
    'papersize': 'a4paper',  # Si tu veux changer la taille du papier
    'classoptions': ',12pt',  # Changer la taille de la police en LaTeX
}
latex_show_urls = 'footnote'

# For imgmath
imgmath_latex_preamble = preambule_latex_2 + couleur_latex

# WARNING : New lines
# For numerotation figures, tables, code block, tab and equations.
numfig = True
numfig_format = {'figure': 'Fig. %s', 'table': 'Tab. %s', 'code-block': 'Code %s'}

math_eqref_format = "({number})"
