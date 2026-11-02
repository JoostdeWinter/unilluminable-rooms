#!/usr/bin/env python3
"""
Bent snakes on the integer 45-45-90 lattice.

For p >= 2, the construction has
    sources = {(4j,0): 0 <= j < p} union {(0,4)}
so there are m = p+1 non-collinear sources, and exactly 12m corners.

The verifier uses exact integer/rational arithmetic and checks:
integer/distinct vertices; admissible edges; no pi angles; strict
simplicity; exact interior lattice-point set; B/C closure; signature;
area; and length-2 edge count.
"""

from __future__ import annotations
from collections import Counter
from fractions import Fraction
from math import gcd
import argparse
import json
from pathlib import Path


Point = tuple[int, int]


def construct(p: int) -> list[Point]:
    if p < 2:
        raise ValueError("p must be at least 2")

    d = 4 * (p - 1)

    bend = [
        (-2, 0), (-1, 1), (-2, 2), (-1, 2), (-1, 3), (-2, 4),
        (-1, 4), (-1, 5), (0, 6), (0, 5), (1, 5), (1, 4),
        (2, 4), (1, 3), (0, 3), (0, 1), (1, 1), (1, 0),
    ]

    upper: list[Point] = []
    for k in range(1, p):
        c = 4 * k
        upper.extend([
            (c - 1, 0), (c - 1, 1), (c, 2),
            (c, 1), (c + 1, 1), (c + 1, 0),
        ])
    upper.append((d + 2, 0))

    lower: list[Point] = []
    for e in range(d, 3, -2):
        lower.extend([(e + 1, -1), (e, -1), (e, -2)])
    lower.extend([
        (3, -1), (2, -2), (2, -1), (1, -1),
        (0, -2), (0, -1), (-1, -1), (-1, 0),
    ])

    return bend + upper + lower


def source_set(p: int) -> set[Point]:
    return {(4 * j, 0) for j in range(p)} | {(0, 4)}


def ptype(point: Point) -> str:
    x, y = point
    if x % 2 == 0 and y % 2 == 0:
        return "A"
    if x % 2 == 1 and y % 2 == 1:
        return "B"
    return "C"


def orient(a: Point, b: Point, c: Point) -> int:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def on_segment(point: Point, a: Point, b: Point) -> bool:
    return (
        orient(a, b, point) == 0
        and min(a[0], b[0]) <= point[0] <= max(a[0], b[0])
        and min(a[1], b[1]) <= point[1] <= max(a[1], b[1])
    )


def segments_intersect(a: Point, b: Point, c: Point, d: Point) -> bool:
    o1, o2 = orient(a, b, c), orient(a, b, d)
    o3, o4 = orient(c, d, a), orient(c, d, b)
    if o1 == 0 and on_segment(c, a, b):
        return True
    if o2 == 0 and on_segment(d, a, b):
        return True
    if o3 == 0 and on_segment(a, c, d):
        return True
    if o4 == 0 and on_segment(b, c, d):
        return True
    return (o1 > 0) != (o2 > 0) and (o3 > 0) != (o4 > 0)


def location(point: Point, vertices: list[Point]) -> str:
    n = len(vertices)
    if any(on_segment(point, vertices[i], vertices[(i + 1) % n]) for i in range(n)):
        return "boundary"

    x, y = point
    inside = False
    for i in range(n):
        a, b = vertices[i], vertices[(i + 1) % n]
        if (a[1] > y) != (b[1] > y):
            x_intersection = Fraction(a[0]) + Fraction(
                (y - a[1]) * (b[0] - a[0]), b[1] - a[1]
            )
            if x_intersection > x:
                inside = not inside
    return "inside" if inside else "outside"


def edge_admissible(a: Point, b: Point) -> bool:
    dx, dy = b[0] - a[0], b[1] - a[1]
    if dx == 0 and dy != 0:
        return True
    if dy == 0 and dx != 0:
        return True
    if dx != 0 and abs(dx) == abs(dy):
        intercept = a[0] - a[1] if dx == dy else a[0] + a[1]
        return intercept % 2 == 0
    return False


def verify(p: int) -> dict:
    vertices = construct(p)
    sources = source_set(p)
    n = len(vertices)

    checks: dict[str, bool] = {}
    checks["count"] = n == 12 * (p + 1)
    checks["distinct"] = len(set(vertices)) == n
    checks["admissible"] = all(
        edge_admissible(vertices[i], vertices[(i + 1) % n]) for i in range(n)
    )
    checks["no_pi"] = all(
        orient(vertices[i - 1], vertices[i], vertices[(i + 1) % n]) != 0
        for i in range(n)
    )

    bad_pair = None
    for i in range(n):
        a, b = vertices[i], vertices[(i + 1) % n]
        for j in range(i + 1, n):
            if j == i + 1 or (i == 0 and j == n - 1):
                continue
            c, d = vertices[j], vertices[(j + 1) % n]
            if segments_intersect(a, b, c, d):
                bad_pair = (i, j)
                break
        if bad_pair is not None:
            break
    checks["simple"] = bad_pair is None

    area2_signed = sum(
        vertices[i][0] * vertices[(i + 1) % n][1]
        - vertices[(i + 1) % n][0] * vertices[i][1]
        for i in range(n)
    )
    area2 = abs(area2_signed)

    boundary_lattice_count = sum(
        gcd(
            abs(vertices[(i + 1) % n][0] - vertices[i][0]),
            abs(vertices[(i + 1) % n][1] - vertices[i][1]),
        )
        for i in range(n)
    )
    pick_interior_count = (area2 - boundary_lattice_count + 2) // 2

    min_x = min(x for x, _ in vertices)
    max_x = max(x for x, _ in vertices)
    min_y = min(y for _, y in vertices)
    max_y = max(y for _, y in vertices)
    inside: list[Point] = []
    boundary: list[Point] = []
    for x in range(min_x, max_x + 1):
        for y in range(min_y, max_y + 1):
            where = location((x, y), vertices)
            if where == "inside":
                inside.append((x, y))
            elif where == "boundary":
                boundary.append((x, y))

    checks["exact_interior_set"] = set(inside) == sources
    checks["pick_consistent"] = len(inside) == pick_interior_count

    missing_bc = [
        point
        for point in boundary
        if ptype(point) in ("B", "C") and point not in set(vertices)
    ]
    checks["closure_BC"] = not missing_bc

    signature = Counter(ptype(point) for point in vertices)
    expected_signature = {
        "A": 3 * (p + 1) + 1,
        "B": 4 * (p + 1),
        "C": 5 * (p + 1) - 1,
    }
    checks["signature"] = dict(signature) == expected_signature

    length_two_edges = []
    for i in range(n):
        a, b = vertices[i], vertices[(i + 1) % n]
        length = gcd(abs(b[0] - a[0]), abs(b[1] - a[1]))
        if length == 2:
            length_two_edges.append(
                (a, b, ((a[0] + b[0]) // 2, (a[1] + b[1]) // 2))
            )
        elif length != 1:
            checks["edge_length"] = False
            break
    else:
        checks["edge_length"] = True
    checks["length_two_count"] = len(length_two_edges) == p

    expected_triangles = 15 * (p + 1) - 3
    checks["triangle_count"] = area2 == expected_triangles

    return {
        "all_pass": all(checks.values()),
        "p": p,
        "m_sources": p + 1,
        "n_corners": n,
        "sources": sorted(sources),
        "signature": dict(signature),
        "twice_area_or_triangle_count": area2,
        "boundary_lattice_points": boundary_lattice_count,
        "interior_lattice_points": inside,
        "length_two_edges": length_two_edges,
        "missing_BC": missing_bc,
        "bad_edge_pair": bad_pair,
        "checks": checks,
        "vertices_clockwise": vertices,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--p", type=int, help="verify one member")
    parser.add_argument(
        "--through", type=int, default=20,
        help="verify every p from 2 through this value (default: 20)",
    )
    parser.add_argument("--json", type=Path, help="write the last result as JSON")
    args = parser.parse_args()

    values = [args.p] if args.p is not None else list(range(2, args.through + 1))
    last = None
    for p in values:
        last = verify(p)
        status = "PASS" if last["all_pass"] else "FAIL"
        print(
            f"{status}: p={p}, sources={last['m_sources']}, "
            f"corners={last['n_corners']}, signature={last['signature']}"
        )
        if not last["all_pass"]:
            print(json.dumps(last, indent=2))
            raise SystemExit(1)

    if args.json and last is not None:
        args.json.write_text(json.dumps(last, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
