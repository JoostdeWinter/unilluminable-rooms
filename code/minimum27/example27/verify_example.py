"""Exact, standalone check of the 27-gon in example.json (Python stdlib only).

An integer pair (u,v) denotes the CARTESIAN point (sqrt(3)*u/2, v/2).
The Euclidean metric is therefore (3*du**2 + dv**2)/4.
The conclusion for all light rays uses the blocking lemma of the paper.
"""
from collections import defaultdict, Counter
from fractions import Fraction as F
from pathlib import Path
import json
import math


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return 3*a[0]*b[0]+a[1]*b[1]


def orient(a, b, c):
    u, v = sub(b, a), sub(c, a)
    return u[0]*v[1]-u[1]*v[0]


def on(p, a, b):
    return orient(a, b, p) == 0 and dot(sub(p, a), sub(p, b)) <= 0


def intersect(a, b, c, d):
    x, y, z, w = orient(a, b, c), orient(a, b, d), orient(c, d, a), orient(c, d, b)
    return (x*y < 0 and z*w < 0) or any((on(c, a, b), on(d, a, b), on(a, c, d), on(b, c, d)))


def reflect(p, a, b):
    e = sub(b, a)
    t = F(dot(sub(p, a), e), dot(e, e))
    return tuple(2*(a[k]+t*e[k])-p[k] for k in (0, 1))


def a_coords(p):
    # A-lattice basis (4,0),(2,6), i.e. (2sqrt(3),0),(sqrt(3),3).
    return F(3*p[0]-p[1], 12), F(p[1], 6)


def is_A(p):
    return all(t.denominator == 1 for t in a_coords(p))


def is_C(p):
    q = a_coords(p)
    return all((2*t).denominator == 1 for t in q) and not is_A(p)


def main():
    data = json.loads((Path(__file__).parent/'example.json').read_text())
    V = [tuple(p) for p in data['boundary']]
    E = list(zip(V, V[1:]+V[:1]))
    assert len(V) == len(set(V)) == 27
    for i, (a, b) in enumerate(E):
        assert orient(V[i-1], a, b) != 0
        for j, (c, d) in enumerate(E):
            if j > i and j-i not in (1, len(V)-1):
                assert not intersect(a, b, c, d), (i, j)

    def closed(p):
        return any(on(p, a, b) for a, b in E) or winding(p) != 0

    def winding(p):
        return sum(1 if a[1] <= p[1] < b[1] and orient(a, b, p) > 0 else
                   -1 if b[1] <= p[1] < a[1] and orient(a, b, p) < 0 else 0 for a, b in E)

    # Check every actual wall, independently of tile labels and group theory.
    for a, b in E:
        t = reflect((0, 0), a, b)
        assert is_A(t)
        cols = [a_coords(sub(reflect(e, a, b), t)) for e in ((4, 0), (2, 6))]
        assert all(z.denominator == 1 for col in cols for z in col)
        assert cols[0][0]*cols[1][1]-cols[1][0]*cols[0][1] == -1
        # Integer affine automorphisms of Lambda preserve (Lambda/2) minus Lambda.

    # Exact bounded enumeration of the entire C set in the closed polygon.
    uv = [tuple(2*t for t in a_coords(p)) for p in V]
    blockers = set()
    for m in range(math.floor(min(p[0] for p in uv)), math.ceil(max(p[0] for p in uv))+1):
        for n in range(math.floor(min(p[1] for p in uv)), math.ceil(max(p[1] for p in uv))+1):
            if m % 2 == n % 2 == 0:
                continue
            p = (2*m+n, 3*n)
            if closed(p):
                assert p in V, ('C point is not a corner', p)
                blockers.add(p)
    assert len(blockers) == 14

    for p in map(tuple, data['sources']):
        assert is_A(p) and winding(p) and not any(on(p, a, b) for a, b in E)

    # Independently verify the tile geometry and all A/B/C labels.
    T = [[tuple(p) for p in t] for t in data['tiles_ABC']]
    incidence = defaultdict(list)
    for i, t in enumerate(T):
        A, B, C = t
        assert is_A(A) and is_C(C)
        assert any(z.denominator != 1 for z in (2*q for q in a_coords(B)))
        assert [dot(sub(X, Y), sub(X, Y)) for X, Y in ((A, B), (A, C), (B, C))] == [16, 12, 4]
        for k, p in enumerate(t):
            incidence[p].append((30, 60, 90)[k])
        for s in T[:i]:
            # A separating edge is necessary and sufficient for convex polygons.
            separated = False
            for r, q in ((t, s), (s, t)):
                sign = 1 if orient(*r) > 0 else -1
                separated |= any(all(sign*orient(r[k], r[(k+1)%3], p) <= 0 for p in q) for k in range(3))
            assert separated
    tile_edges = Counter(frozenset((t[k], t[(k+1)%3])) for t in T for k in range(3))
    assert all(k in (1, 2) for k in tile_edges.values())
    boundary_edges = [tuple(e) for e, count in tile_edges.items() if count == 1]
    for p, q in boundary_edges:
        assert any(on(p, a, b) and on(q, a, b) for a, b in E)
    assert sum(abs(orient(*t)) for t in T) == abs(sum(a[0]*b[1]-a[1]*b[0] for a, b in E))
    angles = Counter(sum(incidence[p]) for p in V)
    assert angles == {270: 14, 30: 8, 120: 3, 60: 2}
    assert all(sum(incidence[p]) == 270 for p in blockers)
    Bs = {t[1] for t in T}
    interior_B = sorted(p for p in Bs if winding(p) and not any(on(p, a, b) for a, b in E))
    flat_B = sorted(p for p in Bs if p not in V and any(on(p, a, b) for a, b in E))
    assert interior_B == [(2, -2), (6, -2)]
    assert len(flat_B) == 8
    assert all(sum(incidence[p]) == 360 for p in interior_B)
    assert all(sum(incidence[p]) == 360 for p in map(tuple, data['sources']))
    print(json.dumps({
        'passed': True, 'arithmetic': 'integers and exact fractions',
        'simple_polygon_corners': len(V), 'holes': 0, 'triangles': len(T),
        'wall_reflections_preserve_A_and_C': True,
        'C_points_in_closed_room': len(blockers), 'all_C_are_270_degree_corners': True,
        'interior_B_encoded': interior_B, 'flat_boundary_B_count': len(flat_B),
        'sources_encoded': data['sources'],
        'conclusion': 'Together with the unfolding lemma: no finite ordinary reflecting path joins the sources.',
    }, indent=2))


if __name__ == '__main__':
    main()
