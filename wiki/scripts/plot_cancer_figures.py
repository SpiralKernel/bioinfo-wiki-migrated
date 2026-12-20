#!/usr/bin/env python3
"""Regenerate the 18 Topic 21 (Somatic Cancer Genomics & Precision Oncology) teaching SVGs."""
import sys

sys.dont_write_bytecode = True

import plot_cancer_g12
import plot_cancer_g34
import plot_cancer_g56

OUT = plot_cancer_g12.OUT


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    paths = []
    for module in (plot_cancer_g12, plot_cancer_g34, plot_cancer_g56):
        for draw in module.FIGURES:
            paths.append(draw())
    for path in paths:
        print(path.name)
    print(f'Generated {len(paths)} SVGs.')


if __name__ == '__main__':
    main()
