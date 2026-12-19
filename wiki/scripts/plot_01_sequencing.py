#!/usr/bin/env python3
"""Compatibility entry point: regenerate the four chapter-01 SVGs.
The shared vector design and analytic models live in plot_sequencing_figures.py.
For all twelve figures use: python scripts/plot_sequencing_figures.py
"""
from plot_sequencing_figures import sanger, phasing, bridge, ion
if __name__ == '__main__':
    for generate in (sanger, phasing, bridge, ion):
        generate()
