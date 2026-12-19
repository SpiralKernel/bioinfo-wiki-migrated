#!/usr/bin/env python3
"""Regenerate the 30 Topic 13 (Layer Chicken Genomics & Breeding) SVGs."""
import plot_poultry_g13
import plot_poultry_g46
import plot_poultry_g710
import plot_poultry_g1115

OUT = plot_poultry_g13.OUT


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    paths = []
    for module in (plot_poultry_g13, plot_poultry_g46, plot_poultry_g710, plot_poultry_g1115):
        for draw in module.FIGURES:
            paths.append(draw())
    for path in paths:
        print(path.name)
    print(f'Generated {len(paths)} SVGs.')


if __name__ == '__main__':
    main()
