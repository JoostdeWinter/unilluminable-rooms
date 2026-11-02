#!/usr/bin/env python3
"""Draw Fig01.png to Fig19.png of the paper from the exact data in this package.

Figure k of the paper is the file Figkk.png.

Run from any directory:  python code/figures/make_paper_figures.py
The figures are written to the package root, beside unilluminable_rooms.tex.
Only matplotlib and numpy are needed. Every polygon is read from the
package's JSON files; nothing is searched or recomputed here.
"""
from pathlib import Path
from fractions import Fraction
import json
import math

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

CODE = Path(__file__).resolve().parents[1]
ROOT = CODE.parent
OUT = ROOT

from matplotlib import font_manager
_names = {f.name for f in font_manager.fontManager.ttflist}
SANS = next((n for n in ('Arial', 'Liberation Sans', 'DejaVu Sans') if n in _names), 'DejaVu Sans')
plt.rcParams.update({
    'font.family': SANS,
    'font.size': 10,
    'mathtext.fontset': 'custom',
    'mathtext.rm': SANS,
    'mathtext.it': SANS + ':italic',
    'mathtext.bf': SANS + ':bold',
    'pdf.fonttype': 42,
})

INK = '#1b2a38'      # walls
FILL = '#dce9f5'     # room
TILE = '#9db1c3'     # tile edges
SRC = '#c0392b'      # sources
BLUE = '#1f6fb2'     # marked boundary points
GOLD = '#f2b544'     # connectors
PATH = '#a8326e'     # light ray
HOLE = '#ffffff'
DPI = 300


def load(rel):
    return json.loads((CODE / rel).read_text(encoding='utf-8'))


def tri_cart(p):
    """Axial coordinates (u,v) -> (u + v/2, sqrt(3) v / 2)."""
    return (p[0] + p[1] / 2.0, math.sqrt(3) * p[1] / 2.0)


def k27_cart(p):
    """Encoded 30-60-90 coordinates (u,v) -> (sqrt(3) u / 2, v / 2)."""
    return (math.sqrt(3) * p[0] / 2.0, p[1] / 2.0)


def trap_cart(p):
    """Encoded trapezoid coordinates (x,y) -> (x, sqrt(3) y)."""
    return (float(Fraction(p[0])), math.sqrt(3) * float(Fraction(p[1])))


def inside(pt, poly):
    x, y = pt
    flag = False
    for a, b in zip(poly, poly[1:] + poly[:1]):
        if (a[1] > y) != (b[1] > y):
            if x < (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1]) + a[0]:
                flag = not flag
    return flag


def room(ax, outer, holes=(), lw=2.2, fill=FILL):
    ax.add_patch(Polygon(outer, closed=True, facecolor=fill, edgecolor=INK,
                         linewidth=lw, joinstyle='miter', zorder=2))
    for h in holes:
        ax.add_patch(Polygon(h, closed=True, facecolor=HOLE, edgecolor=INK,
                             linewidth=lw, joinstyle='miter', zorder=3))


def outline(ax, poly, lw=2.2):
    ax.add_patch(Polygon(poly, closed=True, fill=False, edgecolor=INK,
                         linewidth=lw, joinstyle='miter', zorder=5))


def edges(ax, tiles, conv=lambda p: p, lw=0.6):
    seen = set()
    for t in tiles:
        for a, b in zip(t, t[1:] + t[:1]):
            key = tuple(sorted((tuple(a), tuple(b))))
            if key in seen:
                continue
            seen.add(key)
            pa, pb = conv(a), conv(b)
            ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=TILE, lw=lw, zorder=3)


def lattice_tiles(poly, square=False):
    xs = [p[0] for p in poly]
    ys = [p[1] for p in poly]
    tiles = []
    for x in range(min(xs), max(xs)):
        for y in range(min(ys), max(ys)):
            a, b, c, d = (x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)
            if square:
                cand = [(a, b, c, d)]
            elif (x + y) % 2 == 0:
                cand = [(a, b, c), (a, c, d)]
            else:
                cand = [(a, b, d), (b, c, d)]
            for t in cand:
                cen = (sum(p[0] for p in t) / len(t), sum(p[1] for p in t) / len(t))
                if inside(cen, list(poly)):
                    tiles.append(list(t))
    return tiles


def dot(ax, p, color=SRC, s=42, z=8):
    ax.scatter([p[0]], [p[1]], s=s, color=color, edgecolors='white', linewidths=0.6, zorder=z)


def ring(ax, p, color=BLUE, s=46, z=8):
    ax.scatter([p[0]], [p[1]], s=s, facecolors='white', edgecolors=color, linewidths=1.8, zorder=z)


def cross(ax, p, color=INK, s=46, z=8):
    ax.scatter([p[0]], [p[1]], s=s, marker='x', color=color, linewidths=1.8, zorder=z)


def label(ax, p, text, off, color=INK, size=10, boxed=False):
    kw = {}
    if boxed:
        kw['bbox'] = dict(boxstyle='round,pad=0.06', fc='white', ec='none', alpha=0.9)
    ax.annotate(text, p, xytext=off, textcoords='offset points', color=color,
                fontsize=size, zorder=10, **kw)


def frame(ax, pts, pad=0.5):
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ax.set_xlim(min(xs) - pad, max(xs) + pad)
    ax.set_ylim(min(ys) - pad, max(ys) + pad)
    ax.set_aspect('equal')
    ax.axis('off')


def panel(ax, text, y=-0.04):
    ax.text(0.5, y, text, transform=ax.transAxes, ha='center', va='top', fontsize=11)


def save(fig, name):
    fig.savefig(OUT / name, dpi=DPI, facecolor='white', bbox_inches='tight', pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------- Figure 1
def fig01():
    d = load('single_source/single_source_certificates.json')['constructions']
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.65), gridspec_kw={'width_ratios': [1, 1, 1.12]})
    # (a) pinwheel
    ax = axs[0]
    P = [tuple(p) for p in d['pinwheel_45_45']['polygon']]
    room(ax, P)
    edges(ax, lattice_tiles(P))
    outline(ax, P)
    dot(ax, (0, 0))
    label(ax, (0, 0), '$S$', (5, -13), SRC)
    frame(ax, P, 0.35)
    panel(ax, '(a)')
    # (b) square room
    ax = axs[1]
    P = [tuple(p) for p in d['square16']['polygon']]
    room(ax, P)
    edges(ax, lattice_tiles(P, square=True))
    outline(ax, P)
    dot(ax, (0, 0))
    label(ax, (0, 0), '$S$', (5, -13), SRC)
    for p in d['square16']['additional_certified_boundary_dark_points']:
        ring(ax, p, color=SRC)
    frame(ax, P, 0.35)
    panel(ax, '(b)')
    # (c) 30-30-120 star
    ax = axs[2]
    s = d['star_30_30']
    P = [tri_cart(p) for p in s['polygon']]
    room(ax, P)
    edges(ax, s['tiles'], tri_cart)
    outline(ax, P)
    dot(ax, (0, 0))
    label(ax, (0, 0), '$S$', (5, -13), SRC)
    frame(ax, P, 0.35)
    panel(ax, '(c)')
    fig.subplots_adjust(wspace=0.12)
    save(fig, 'Fig01.png')


# ------------------------------------------------- Figure 5 (assemblies)
def ptype(q):
    x, y = q
    if x % 2 == 0 and y % 2 == 0:
        return 'A'
    if x % 2 and y % 2:
        return 'B'
    return 'C'


def fig02():
    datas = [load('assemblies/degree3_tree.json'), load('assemblies/closed_snake.json')]
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.5), gridspec_kw={'width_ratios': [1.15, 1]})
    for ax, d, tag in zip(axs, datas, ['(a)', '(b)']):
        conn = {tuple(c) for c in d['connector_C_points']}
        for t in d['triangles']:
            c = next(tuple(v) for v in t if ptype(v) == 'C')
            ax.add_patch(Polygon(t, closed=True, facecolor=GOLD if c in conn else FILL,
                                 edgecolor=TILE, linewidth=0.6, zorder=2))
        loops = d['boundary_loops']
        for lp in loops:
            outline(ax, [tuple(v) for v in lp])
        for p in d['sources']:
            dot(ax, p)
        corners = {tuple(v) for lp in d['boundary_loops'] for v in lp}
        marked = {tuple(v) for lp in d['boundary_loops_with_flat_marks'] for v in lp}
        flats = sorted(marked - corners)
        assert len(flats) == len(d['connector_C_points'])
        for p in flats:
            ring(ax, p, color=INK, s=30)
        pts = [tuple(v) for lp in loops for v in lp]
        frame(ax, pts, 0.4)
        panel(ax, tag)
    fig.subplots_adjust(wspace=0.08)
    save(fig, 'Fig05.png')


# ------------------------------------- Figure 6 (other corner rules)
def fig03():
    fig = plt.figure(figsize=(7.0, 5.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 0.8], height_ratios=[1, 1.05])
    axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    # (a) 27-gon
    ax = axs[0]
    e = load('minimum27/example27/example.json')
    P = [k27_cart(p) for p in e['boundary']]
    room(ax, P, lw=1.9)
    edges(ax, e['tiles_ABC'], k27_cart, lw=0.45)
    outline(ax, P, lw=1.9)
    for p, t, off in zip(e['sources'], ['$P$', '$Q$'], [(-4, 6), (-4, 6)]):
        q = k27_cart(p)
        dot(ax, q, s=36)
        label(ax, q, t, off, SRC, boxed=True)
    for p in e['interior_B']:
        cross(ax, k27_cart(p), color=BLUE, s=34)
    for p in e['flat_B']:
        ring(ax, k27_cart(p), color=BLUE, s=22)
    frame(ax, P, 0.3)
    panel(ax, '(a)', y=-0.02)
    # (b) nonagon
    ax = axs[1]
    n = load('nonagon/nonagon.json')
    P = [tri_cart(p) for p in n['vertices']]
    room(ax, P, lw=1.9)
    edges(ax, n['faces'], tri_cart, lw=0.45)
    outline(ax, P, lw=1.9)
    for p, t, off in zip([(0, 0), (6, 0), (0, 6)], ['$A_1$', '$A_2$', '$A_3$'],
                         [(-17, -12), (4, -12), (6, 0)]):
        q = tri_cart(p)
        ring(ax, q, color=SRC, s=40)
        label(ax, q, t, off, SRC)
    cross(ax, tri_cart((2, 2)), color=BLUE, s=34)
    frame(ax, P, 0.45)
    panel(ax, '(b)', y=-0.02)
    # (c) 42-gon
    ax = axs[2]
    r = load('symmetry_rooms/interior_42_room.json')
    P = [tuple(p) for p in r['boundary']]
    room(ax, P, lw=1.9)
    edges(ax, lattice_tiles(P), lw=0.45)
    outline(ax, P, lw=1.9)
    for p, t, off in [((0, 0), '$P$', (-13, 3)), ((0, -2), "$P'$", (6, -12)),
                      ((4, 0), '$Q$', (-15, 4)), ((-4, -2), "$Q'$", (5, -13))]:
        dot(ax, p, s=36)
        label(ax, p, t, off, SRC, boxed=True)
    cross(ax, (0, -1), color=BLUE, s=40)
    label(ax, (0, -1), '$F$', (-13, -4), BLUE, boxed=True)
    frame(ax, P, 0.3)
    panel(ax, '(c)', y=-0.02)
    fig.subplots_adjust(wspace=0.08, hspace=0.12)
    save(fig, 'Fig06.png')


# ------------------------------------------------ Figure 7 (trapezoids)
def fig04():
    d = load('trapezoid_rings/verified_examples.json')[0]
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.7), gridspec_kw={'width_ratios': [0.75, 1.25]})
    # (a) the trapezoid
    ax = axs[0]
    T = [trap_cart(p) for p in d['base_ABCD']]
    room(ax, T)
    for p, t, off in zip(T, ['$A$', '$B$', '$C$', '$D$'], [(-10, -13), (2, -13), (3, 3), (-10, 3)]):
        label(ax, p, t, off, INK, 11)
    frame(ax, T, 0.9)
    ax.set_ylim(-3.2, 4.8)
    panel(ax, '(a)', y=0.02)
    # (b) the ring with the return
    ax = axs[1]
    outer, hole = ([trap_cart(p) for p in lp] for lp in d['boundary_loops'])
    room(ax, outer, [hole])
    for a, b in [((-6, 0), (-3, 1)), ((6, 0), (3, 1)), ((0, 6), (0, 4))]:
        pa, pb = trap_cart(a), trap_cart(b)
        ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=TILE, lw=1.0, ls=(0, (3, 2.5)), zorder=3)
    path = [trap_cart(p) for p in d['return']['path']]
    ax.plot([p[0] for p in path], [p[1] for p in path], color=PATH, lw=1.6, zorder=6)
    for i in range(len(path) - 1):
        a, b = path[i], path[i + 1]
        t0, t1 = 0.50, 0.58
        ax.annotate('', xy=(a[0] + t1 * (b[0] - a[0]), a[1] + t1 * (b[1] - a[1])),
                    xytext=(a[0] + t0 * (b[0] - a[0]), a[1] + t0 * (b[1] - a[1])),
                    arrowprops=dict(arrowstyle='-|>', color=PATH, lw=1.2, mutation_scale=10), zorder=7)
    offs = [(-2, -14), (6, 0), (2, 5), (-13, 0), (-8, -14)]
    for i, p in enumerate(path[1:-1], 1):
        ax.scatter([p[0]], [p[1]], s=20, color=PATH, zorder=7)
        label(ax, p, str(i), offs[i - 1], PATH, 9)
    G = path[0]
    dot(ax, G, s=40)
    label(ax, G, '$G$', (6, -2), SRC, 11)
    # transported labels of the two tiles at G
    ax.text(-0.5, 7.9, '$B$', fontsize=9, color=INK, ha='center')
    ax.text(0.5, 7.9, '$A$', fontsize=9, color=INK, ha='center')
    frame(ax, outer, 0.5)
    panel(ax, '(b)', y=0.0)
    fig.subplots_adjust(wspace=0.05)
    save(fig, 'Fig07.png')


# ---------------------------------------------------------- catalogue plates
def plate(rooms, ncols, width, name, draw_extra=None, titles=None, row_h=1.25, lw=1.5):
    nrows = math.ceil(len(rooms) / ncols)
    xs = [p[0] for r in rooms for lp in r['loops'] for p in lp]
    ys = [p[1] for r in rooms for lp in r['loops'] for p in lp]
    # common half-widths relative to each room's own centre box, so all rooms share one scale
    spans_x = []
    spans_y = []
    for r in rooms:
        px = [p[0] for lp in r['loops'] for p in lp]
        py = [p[1] for lp in r['loops'] for p in lp]
        spans_x.append(max(px) - min(px))
        spans_y.append(max(py) - min(py))
    hx = max(spans_x) / 2 + 0.45
    hy = max(spans_y) / 2 + 0.45
    fig, axs = plt.subplots(nrows, ncols, figsize=(width, row_h * nrows + 0.1), squeeze=False)
    for ax in axs.flat:
        ax.axis('off')
    for k, (ax, r) in enumerate(zip(axs.flat, rooms)):
        loops = r['loops']
        room(ax, loops[0], loops[1:], lw=lw)
        for s in r['sources']:
            dot(ax, s, s=18)
        if draw_extra:
            draw_extra(ax, r)
        px = [p[0] for lp in loops for p in lp]
        py = [p[1] for lp in loops for p in lp]
        cx = (max(px) + min(px)) / 2
        cy = (max(py) + min(py)) / 2
        ax.set_xlim(cx - hx, cx + hx)
        ax.set_ylim(cy - hy, cy + hy)
        ax.set_aspect('equal')
        ax.set_title(titles[k], fontsize=8.5, pad=1.5)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.97, bottom=0.01, wspace=0.06, hspace=0.28)
    save(fig, name)


def small_plates():
    D = load('rooms_with_holes/post_rooms.json')['catalogues']

    def post(ax, r):
        for p in r['posts']:
            cross(ax, p, s=26)

    for key, ncols, name, row_h in [('18', 3, 'Fig02.png', 1.55), ('19', 4, 'Fig08.png', 1.25)]:
        reps = D[key]['representatives']
        rooms = [{'loops': r['loops'], 'sources': r['sources'], 'posts': r['posts']} for r in reps]
        plate(rooms, ncols, 6.4 if key == '19' else 5.2, name, post,
              [f"Type {r['class']}" for r in reps], row_h=row_h)
    reps = D['20_partition']['representatives']
    rooms = [{'loops': [r['outer']], 'sources': r['sources'], 'partition': r['partition']} for r in reps]

    def part(ax, r):
        (a, b) = r['partition']
        ax.plot([a[0], b[0]], [a[1], b[1]], color=SRC, lw=2.6, solid_capstyle='butt', zorder=7)

    plate(rooms, 4, 6.4, 'Fig03.png', part, [f"Type {r['class']}" for r in reps], row_h=1.3)
    P = load('rooms_with_holes/pinched_rooms.json')['representatives']
    rooms = [{'loops': [r['outer'], r['inner']], 'sources': r['sources'], 'pinch': r['pinch']} for r in P]

    def pinch(ax, r):
        ring(ax, r['pinch'], color=BLUE, s=24)

    plate(rooms, 4, 6.4, 'Fig04.png', pinch, [f"Type {r['class']}" for r in P], row_h=1.75)


def catalogue_plates():
    rows = json.loads((ROOT / 'data' / 'hole_free_catalogue.json').read_text(encoding='utf-8'))['rooms']
    for r in rows:
        r['loops'] = [r['polygon']]
    t24 = [r for r in rows if r['corners'] == 24]
    t25a = [r for r in rows if r['corners'] == 25 and r['sources'][1] == [4, 0]]
    t25o = [r for r in rows if r['corners'] == 25 and r['sources'][1] == [4, 2]]
    s34 = [r for r in rows if r['corners'] == 34]
    assert (len(t24), len(t25a), len(t25o), len(s34)) == (12, 65, 24, 14)
    specs = [(t24, 3, 'Fig09.png', 1.55), (t25a[:24], 4, 'Fig10.png', 1.28),
             (t25a[24:48], 4, 'Fig11.png', 1.28), (t25a[48:], 4, 'Fig12.png', 1.28),
             (t25o, 4, 'Fig13.png', 1.55), (s34, 3, 'Fig14.png', 1.65)]
    for rooms, ncols, name, row_h in specs:
        plate(rooms, ncols, 6.4, name, None, [r['id'] for r in rooms], row_h=row_h, lw=1.4)


def further_plates():
    """Figures 15 to 19: rooms with one source and 13 sides, several posts, one hole, and 27-gons on K."""
    one = load('single_source/one_source_census_N20.json')['counts']['13']['representatives']
    rooms = [{'loops': [r['polygon']], 'sources': [(0, 0)]} for r in one]
    plate(rooms, 3, 5.2, 'Fig15.png', None, [f'Type {k}' for k in range(1, len(rooms) + 1)], row_h=1.75)

    def post(ax, r):
        for p in r['posts']:
            cross(ax, p, s=26)

    for key, fname, name, ncols, width in [('17_2', 'rooms_with_holes/posts_k2_n17.json', 'Fig16.png', 3, 5.2),
                                           ('16_3', 'rooms_with_holes/posts_k3_n16.json', 'Fig17.png', 4, 6.4)]:
        reps = load(fname)['types'][key]
        rooms = [{'loops': r['loops'], 'sources': r['sources'], 'posts': r['posts']} for r in reps]
        plate(rooms, ncols, width, name, post, [f'Type {k}' for k in range(1, len(rooms) + 1)], row_h=1.55)
    reps = load('rooms_with_holes/hole_rooms.json')['types']['26']
    rooms = [{'loops': r['loops'], 'sources': r['sources']} for r in reps]
    plate(rooms, 4, 6.4, 'Fig18.png', None, [f'Type {k}' for k in range(1, len(rooms) + 1)], row_h=1.6)
    reps = load('minimum27/rooms27_types.json')['representatives']
    rooms = [{'loops': [[k27_cart(q) for q in r['boundary']]], 'sources': [k27_cart((0, 0)), k27_cart((8, 0))]} for r in reps]
    plate(rooms, 5, 6.4, 'Fig19.png', None, [f'Type {k}' for k in range(1, len(rooms) + 1)], row_h=0.85, lw=1.4)


if __name__ == '__main__':
    fig01()
    fig02()
    fig03()
    fig04()
    small_plates()
    catalogue_plates()
    further_plates()
    print('Wrote Fig01.png to Fig19.png in', OUT)
