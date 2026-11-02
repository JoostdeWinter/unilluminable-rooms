#!/usr/bin/env python3
"""Lattice rooms on T with two sources and one hole (Theorem 4.8).

The boundary of the room consists of two disjoint simple closed polygons.
By Lemmas 2.4 and 2.5, with M = 2 and h = 1,
    N = 20 + 2f + 3*delta + Q   and   T = 24 + 3f + 3*delta + Q,
so N <= 26 gives f <= 3 and T <= 33: at most nine tiles lie outside the two
modules. The sources then have sup-distance at most 9 + 4 = 13, so after a
symmetry of T they are (0,0) and (2a,2b) with 0 <= b <= a <= 6, and every
tile lies within 9 cells of a module. The search is that of
room_search_shared_grid.py, extended to accept one hole; every room found is
checked again by verify_posts.verify.

Usage: python hole_search.py
"""
from collections import Counter, defaultdict
from pathlib import Path
import importlib.util
import json
import sys
import time

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('room_search', HERE.parent / 'hole_free_census' / 'room_search_shared_grid.py')
rs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rs)
sys.path.insert(0, str(HERE))
from verify_posts import verify  # noqa: E402

BUDGET, NMAX, AMAX, MARGIN = 33, 26, 6, 12


def search(grid, sources, budget, nmax):
    start = 0
    for v in sources:
        start |= grid.vm[grid.vi[v]]
    seen = set()
    found = defaultdict(set)

    def can_connect(S, remaining):
        reach = S & -S
        for cost in range(remaining + 1):
            while True:
                adjacent = 0
                for i in grid.selected(reach):
                    adjacent |= grid.nb[i]
                enlarged = reach | (adjacent & S)
                if enlarged == reach:
                    break
                reach = enlarged
            if reach & S == S:
                return True
            if cost < remaining:
                reach |= adjacent
        return False

    def visit(S):
        if S.bit_count() > budget or S in seen:
            return
        seen.add(S)
        if not can_connect(S, budget - S.bit_count()):
            return
        touched = set(v for i in grid.selected(S) for v in grid.tv[i])
        best = None
        bestscore = None
        for v in touched:
            mask = grid.mask(S, v)
            if mask in grid.allowed[v]:
                continue
            adds = [sum(1 << grid.inc[v][j] for j in range(len(grid.inc[v])) if a >> j & 1)
                    for a in grid.repairs[v][mask] if S.bit_count() + a.bit_count() <= budget]
            if not adds:
                return
            score = (len(adds), -min(a.bit_count() for a in adds))
            if bestscore is None or score < bestscore:
                best, bestscore = adds, score
        if best is not None:
            for a in best:
                visit(S | a)
            return
        info = grid.inspect(S)
        if info['n'] <= nmax:
            loops = grid.boundary(S)
            outer = [p for p in loops if rs.area2(p) > 0]
            if len(outer) == 1 and len(loops) == 2:
                record = {'loops': loops, 'posts': [], 'sources': info['M'], 'corners': info['n'],
                          'holes': 1, 'triangles': S.bit_count()}
                verify(record)
                found[info['n']].add(S)
        if S.bit_count() == budget:
            return
        frontier = 0
        for i in grid.selected(S):
            frontier |= grid.nb[i]
        frontier &= ~S
        for i in grid.selected(frontier):
            visit(S | (1 << i))

    visit(start)
    return found


def main():
    t = time.time()
    rows = []
    rooms = {}
    for a in range(1, AMAX + 1):
        for b in range(a + 1):
            sources = [(0, 0), (2 * a, 2 * b)]
            grid = rs.Grid('tri', (-MARGIN, 2 * a + MARGIN + 1, -MARGIN, 2 * b + MARGIN + 1))
            found = search(grid, sources, BUDGET, NMAX)
            rows.append({'sources': sources, 'rooms': {str(n): len(v) for n, v in found.items()}})
            group = rs.transforms(sources)
            for n, sets in found.items():
                orbits = defaultdict(list)
                for S in sets:
                    orbits[rs.canonical(grid, S, group)].append(S)
                rooms.setdefault(str(n), []).extend(
                    {'sources': sources, 'loops': grid.boundary(min(v)), 'orbit_size': len(v),
                     'tiles': [grid.tiles[i] for i in grid.selected(min(v))]} for k, v in sorted(orbits.items()))
    result = {'tile_budget': BUDGET, 'max_sides': NMAX, 'positions': rows,
              'counts': {n: {'rooms': sum(r['orbit_size'] for r in v), 'types': len(v),
                             'orbit_sizes': dict(Counter(r['orbit_size'] for r in v))} for n, v in rooms.items()},
              'types': rooms}
    (HERE / 'hole_rooms.json').write_text(json.dumps(result, indent=1) + '\n')
    print(json.dumps(result['counts']), round(time.time() - t, 1), 's')


if __name__ == '__main__':
    main()
