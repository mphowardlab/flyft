# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

import datetime
import os
import pathlib
import sys

# on read the docs, we spoof the installation to decrease build time
if os.getenv("READTHEDOCS"):
    sys.path.insert(0, str(pathlib.Path("../../python").resolve()))

project = "flyft"
year = datetime.date.today().year
copyright = f"2021-{year}, Auburn University"
author = "Michael P. Howard"
version = "0.1.0"
release = "0.1.0"

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.intersphinx",
    "sphinx.ext.mathjax",
    "sphinx.ext.napoleon",
    "sphinx_design",
    "sphinx_favicon",
    "myst_parser",
]

templates_path = ["_templates"]
exclude_patterns = []

default_role = "any"

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = "furo"
html_static_path = []
html_theme_options = {
    "navigation_with_keys": True,
    "top_of_page_buttons": [],
    "dark_css_variables": {
        "color-brand-primary": "#ef904d",
        "color-brand-content": "#ef904d",
        "color-admonition-background": "#ef904d",
    },
    "light_css_variables": {
        "color-brand-primary": "#e86100",
        "color-brand-content": "#e86100",
        "color-admonition-background": "#e86100",
    },
    "sidebar_hide_name": True,
}
html_logo = "_images/flyft_logo.svg"
html_favicon = "_images/flyft_icon.svg"

# -- Options for autodoc & autosummary ---------------------------------------

autosummary_generate = True

autodoc_default_options = {"inherited-members": None, "special-members": False}

autodoc_mock_imports = ["flyft._flyft"]

# -- Options for intersphinx -------------------------------------------------

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable", None),
}
