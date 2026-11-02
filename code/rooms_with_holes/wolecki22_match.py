#!/usr/bin/env python3
"""Match Wolecki's 22-sided room with the pinched-hole catalogue.

A. Wolecki, Illumination in rational billiards, arXiv:1905.09358v3 (2024),
Figure 1, shows a 22-sided room with a triangular hole that touches the outer
boundary at one point, and two marked points. The coordinates below were
transcribed from that figure on the integer grid of the 45-45-90 tiling,
with the lower marked point at the origin (unit = one grid step).

The script maps the transcribed room onto the normalised source pair
(0,0), (2,-2) and compares it, under the four symmetries of that pair, with
the four representatives in pinched_rooms.json.
Standard library only.
"""
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent

OUTER = [(2, 4), (2, 3), (3, 3), (4, 2), (3, 2), (3, 1), (2, 0), (1, 0), (1, -1),
         (0, -1), (0, -2), (-1, -1), (-1, 0), (-2, 0), (-1, 1), (0, 1), (0, 2),
         (1, 2), (1, 3)]
HOLE = [(1, 1), (2, 1), (2, 0)]
SOURCES = [(0, 0), (2, 2)]


def cyc(poly):
    p = [tuple(v) for v in poly]
    return min(tuple(w[i:] + w[:i]) for w in (p, p[::-1]) for i in range(len(w)))


def pair_symmetries():
    """Symmetries of the tiling that map {(0,0),(2,-2)} onto itself."""
    return [lambda v: v,
            lambda v: (-v[1], -v[0]),          # reflection in x + y = 0
            lambda v: (v[1] + 2, v[0] - 2),    # reflection in x - y = 2
            lambda v: (2 - v[0], -2 - v[1])]   # half-turn about (1,-1)


def main():
    assert len(OUTER) + len(HOLE) == 22
    assert set(OUTER) & set(HOLE) == {(2, 0)}
    flip = lambda v: (v[0], -v[1])            # brings the sources to (0,0), (2,-2)
    assert sorted(map(flip, SOURCES)) == [(0, 0), (2, -2)]
    outer = [flip(v) for v in OUTER]
    hole = [flip(v) for v in HOLE]
    data = json.loads((HERE / 'pinched_rooms.json').read_text())
    matches = sorted({r['class'] for r in data['representatives'] for g in pair_symmetries()
                      if cyc([g(v) for v in outer]) == cyc(r['outer'])
                      and cyc([g(v) for v in hole]) == cyc(r['inner'])})
    assert matches == [2], matches
    print(json.dumps({'wolecki_figure1_matches_pinched_type': matches[0], 'sides': 22,
                      'outer_corners_including_contact': len(OUTER), 'hole_corners': len(HOLE)}))


if __name__ == '__main__':
    main()
