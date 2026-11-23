"""Pinned upstream code used only by the PASSAGE comparator.

The released modules import their package by its original top-level name.
Register that name locally so they remain byte-identical and importable from
this isolated namespace.
"""

import sys

from . import passage_analysis


sys.modules.setdefault("passage_analysis", passage_analysis)
