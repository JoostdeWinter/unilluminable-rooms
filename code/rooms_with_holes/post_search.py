#!/usr/bin/env python3
"""Rooms on T with two or more sources and up to four posts (Theorem 4.3).

A post is an interior B- or C-point of the room; every other B- and C-point
is a corner. With k_C posts at C-points and k_B posts at B-points
(k = k_C + k_B), Lemmas 2.4 and 2.5 give
    N = 10M + 2 + 2f + 3*delta + Q - 4k_C - 2k_B,   T = N + 2M + 2k - 2 + f.
For given bounds on N and k this bounds T, hence the number of tiles outside
the sixteen tiles at two of the sources, the distance between these sources
and the extent of the room. The search is that of room_search_shared_grid.py
with full stars allowed at B- and C-points; every room found is checked
again by verify_posts.verify.

Usage: python post_search.py KMAX NMAX     (the paper uses 1 18, 2 17, 3 16, 4 15)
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

kind = rs.kind


class PostGrid(rs.Grid):
    """The tiling T with interior B- and C-points allowed (posts)."""

    def __init__(self, box):
        super().__init__('tri', box)
        for vi, v in enumerate(self.vertices):
            size = 8 if kind(v) != 'C' else 4
            if kind(v) == 'A' or len(self.inc[vi]) != size:
                continue
            allowed = self.allowed[vi]
            allowed.add((1 << size) - 1)
            repairs = {}
            for mask in range(1 << size):
                if mask in allowed:
                    continue
                larger = [a ^ mask for a in allowed if a & mask == mask]
                repairs[mask] = [a for a in larger if not any(b != a and b & a == b for b in larger)]
            self.repairs[vi] = repairs


def bounds(nmax, kmax):
    """Largest number of tiles of a room with N <= nmax, k <= kmax, M >= 2."""
    best = 0
    for M in range(2, 12):
        for k in range(kmax + 1):
            for N in range(nmax + 1):
                slack = N - 10 * M - 2 + 4 * k  # >= 2f
                if slack >= 0:
                    best = max(best, N + 2 * M + 2 * k - 2 + slack // 2)
    return best


def search(grid, sources, budget, nmax, kmax):
    start = 0
    for v in sources:
        start |= grid.vm[grid.vi[v]]
    seen = set()
    found = defaultdict(set)

    def posts(S):
        touched = set(v for i in grid.selected(S) for v in grid.tv[i])
        return sorted(grid.vertices[v] for v in touched
                      if kind(grid.vertices[v]) != 'A' and grid.mask(S, v).bit_count() == len(grid.inc[v]))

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
        if len(posts(S)) > kmax or not can_connect(S, budget - S.bit_count()):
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
            P = posts(S)
            sources_found = [p for p in info['M'] if kind(p) == 'A']
            if len(loops) == 1 and len(sources_found) >= 2:
                verify({'loops': loops, 'posts': P, 'sources': sources_found, 'corners': info['n'],
                        'holes': 0, 'triangles': S.bit_count()})
                found[(info['n'], len(P))].add(S)
        if S.bit_count() == budget:
            return
        frontier = 0
        for i in grid.selected(S):
            frontier |= grid.nb[i]
        frontier &= ~S
        for i in grid.selected(frontier):
            visit(S | (1 << i))

    visit(start)
    return found, posts


def main(kmax, nmax):
    t = time.time()
    budget = bounds(nmax, kmax)
    dist = budget - 16 + 2          # sup-distance of the two sources
    margin = budget - 16 + 3
    rooms = defaultdict(list)
    for a in range(1, dist // 2 + 1):
        for b in range(a + 1):
            sources = [(0, 0), (2 * a, 2 * b)]
            grid = PostGrid((-margin, 2 * a + margin + 1, -margin, 2 * b + margin + 1))
            found, posts = search(grid, sources, budget, nmax, kmax)
            group = rs.transforms(sources)
            for (n, k), sets in found.items():
                orbits = defaultdict(list)
                for S in sets:
                    orbits[rs.canonical(grid, S, group)].append(S)
                for key, v in sorted(orbits.items()):
                    S = min(v)
                    rooms[f'{n}_{k}'].append({'sources': sources, 'loops': grid.boundary(S), 'posts': posts(S),
                                              'orbit_size': len(v), 'tiles': [grid.tiles[i] for i in grid.selected(S)]})
    result = {'kmax': kmax, 'nmax': nmax, 'tile_budget': budget, 'source_distance': dist,
              'counts': {key: {'rooms': sum(r['orbit_size'] for r in v), 'types': len(v)} for key, v in sorted(rooms.items())},
              'types': rooms}
    (HERE / f'posts_k{kmax}_n{nmax}.json').write_text(json.dumps(result, indent=1) + '\n')
    print(json.dumps(result['counts']), round(time.time() - t, 1), 's')


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
