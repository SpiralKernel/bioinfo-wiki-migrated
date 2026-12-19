#!/usr/bin/env python3
"""Regenerate the 18 GWAS teaching SVGs in chapter order."""
import xml.etree.ElementTree as ET

import plot_gwas_g12
import plot_gwas_g34
import plot_gwas_g56

OUT = plot_gwas_g12.OUT


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    # The middle batch returns SVG objects; the other batches save their own SVGs.
    paths = [draw() for draw in plot_gwas_g12.FIGURES]
    for draw in plot_gwas_g34.FIGURES:
        figure = draw()
        path = OUT / figure.name
        ET.indent(figure.root, space='  ')
        ET.ElementTree(figure.root).write(path, encoding='utf-8', xml_declaration=True)
        paths.append(path)
    paths.extend(draw() for draw in plot_gwas_g56.FIGURES)
    for path in paths:
        print(path.name)
    print(f'Generated {len(paths)} SVGs.')


if __name__ == '__main__':
    main()
