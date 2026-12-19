#!/usr/bin/env python3
"""Regenerate the 18 Topic 10 (Spatial Omics & Multi-modal Integration) teaching SVGs in chapter order."""
import plot_spatial_g12
import plot_spatial_g34
import plot_spatial_g56

OUT = plot_spatial_g12.OUT


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    paths = []
    for module in (plot_spatial_g12, plot_spatial_g34, plot_spatial_g56):
        for draw in module.FIGURES:
            paths.append(draw())
    for path in paths:
        print(path.name)
    print(f'Generated {len(paths)} SVGs.')


if __name__ == '__main__':
    main()
