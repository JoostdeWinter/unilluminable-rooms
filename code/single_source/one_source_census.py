#!/usr/bin/env python3
"""Lattice rooms on T without holes and with exactly one source (Section 3.1).

For one source, Corollary 2.6 gives f <= (N-12)/2 and Lemma 2.4 gives
T = N + f, so a room with at most NMAX sides has at most
max(N + (N-12)//2) tiles. The search of room_search_shared_grid.py is
exhaustive up to that number of tiles. Every room found is checked again by
the independent checker validate_census.verify, and types are counted up to
the eight symmetries of the tiling that fix the source (Lemma 2.7).

Usage: python one_source_census.py [NMAX [OUTDIR]]   (default 17; the paper uses 20)
"""
from collections import Counter
from pathlib import Path
import importlib.util
import json
import sys

HERE = Path(__file__).resolve().parent
CENSUS = HERE.parent / 'hole_free_census'


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


rs = load('room_search', CENSUS / 'room_search_shared_grid.py')
vc = load('validate_census', CENSUS / 'validate_census.py')


def census(nmax):
    budget = max(n + (n - 12) // 2 for n in range(12, nmax + 1))
    grid = rs.Grid('tri', (-budget - 2, budget + 3, -budget - 2, budget + 3))
    found, stats = grid.search([(0, 0)], budget, nmax, 12)
    group = rs.transforms([(0, 0)])
    counts = {}
    for n in sorted(found):
        rooms = [S for S in found[n] if grid.inspect(S)['M'] == [(0, 0)]]
        for S in rooms:
            info = grid.inspect(S)
            record = {'mode': 'tri', 'n': n, 'T': S.bit_count(), 'polygon': grid.boundary(S)[0],
                      'tiles': [grid.tiles[i] for i in grid.selected(S)], 'M': info['M'], 'f': info['f'],
                      'signature': info['signature'], 'bad': info['bad'], 'sources': [(0, 0)]}
            vc.verify(record)
        orbits = {}
        for S in rooms:
            orbits.setdefault(rs.canonical(grid, S, group), []).append(S)
        counts[str(n)] = {'rooms': len(rooms), 'types': len(orbits),
                          'tiles': dict(sorted(Counter(S.bit_count() for S in rooms).items()))}
        if n <= 14:
            counts[str(n)]['representatives'] = [
                {'polygon': grid.boundary(min(v))[0], 'orbit_size': len(v)} for k, v in sorted(orbits.items())]
        print(n, {k: v for k, v in counts[str(n)].items() if k != 'representatives'}, flush=True)
    return {'nmax': nmax, 'tile_budget': budget, 'counts': counts, 'visited_states': stats.get('visited')}


if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 17
    result = census(nmax)
    outdir = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE
    (outdir / f'one_source_census_N{nmax}.json').write_text(json.dumps(result, indent=2) + '\n')
