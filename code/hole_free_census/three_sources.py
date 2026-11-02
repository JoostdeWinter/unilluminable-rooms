#!/usr/bin/env python3
"""Hole-free lattice rooms on T with three sources and at most 35 sides (Theorem 6.5).

By Lemmas 2.4 and 2.5, a room with M = 3 sources satisfies
    N = 32 + 2f + 3*delta + Q   and   T = 36 + 3f + 3*delta + Q,
so N <= 35 gives T <= 40: at most four tiles lie outside the three modules
(the eight tiles at a source and its four wings). Two modules joined through
k such tiles have sources at sup-distance at most k + 4 <= 8, and every tile
lies within 4 cells of a module. The script lists all positions of three
sources whose sup-distance graph with threshold 8 is connected, one per class
under the symmetries of T, and searches each with room_search_shared_grid.py
up to 40 tiles. A positive control repeats the search at 36 sides for the
straight and bent snakes.

Usage: python three_sources.py
"""
from pathlib import Path
import importlib.util
import json
import time

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('room_search', HERE / 'room_search_shared_grid.py')
rs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rs)

MAPS = [(sw, sx, sy) for sw in (0, 1) for sx in (1, -1) for sy in (1, -1)]


def linear(p, m):
    x, y = p
    if m[0]:
        x, y = y, x
    return m[1] * x, m[2] * y


def canonical(points):
    best = None
    for m in MAPS:
        q = [linear(p, m) for p in points]
        for o in q:
            key = tuple(sorted((a[0] - o[0], a[1] - o[1]) for a in q))
            best = key if best is None or key < best else best
    return best


def configurations(dist=8):
    near = lambda a, b: max(abs(a[0] - b[0]), abs(a[1] - b[1])) <= dist
    pts = [(x, y) for x in range(-2 * dist, 2 * dist + 1, 2) for y in range(-2 * dist, 2 * dist + 1, 2)]
    out = set()
    for s2 in pts:
        if s2 == (0, 0) or not near((0, 0), s2):
            continue
        for s3 in pts:
            if s3 in ((0, 0), s2) or not (near((0, 0), s3) or near(s2, s3)):
                continue
            out.add(canonical([(0, 0), s2, s3]))
    return sorted(out)


def search(sources, budget, nmin, nmax, margin):
    xs = [s[0] for s in sources]
    ys = [s[1] for s in sources]
    grid = rs.Grid('tri', (min(xs) - margin, max(xs) + margin + 1, min(ys) - margin, max(ys) + margin + 1))
    found, stats = grid.search(list(sources), budget, nmax, nmin)
    return grid, found, stats


def main():
    start = time.time()
    rows = []
    for sources in configurations():
        grid, found, stats = search(sources, 40, 0, 35, 8)
        rows.append({'sources': sources, 'rooms': sum(len(v) for v in found.values()), 'visited': stats.get('visited')})
    assert all(r['rooms'] == 0 for r in rows)
    controls = {}
    for name, sources in [('straight', [(0, 0), (4, 0), (8, 0)]), ('bent', [(0, 0), (4, 0), (0, 4)])]:
        grid, found, stats = search(sources, 42, 36, 36, 10)
        controls[name] = len(found.get(36, ()))
        assert controls[name] > 0
    result = {'configurations': len(rows), 'tile_budget': 40, 'max_sides': 35, 'rooms_found': 0,
              'positive_controls_36_sides': controls, 'per_configuration': rows}
    (HERE / 'three_sources_summary.json').write_text(json.dumps(result, indent=1) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'per_configuration'}), round(time.time() - start, 1), 's')


if __name__ == '__main__':
    main()
