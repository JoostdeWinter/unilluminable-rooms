"""Consistency checks.

1. The census validator rejects ten corrupted search summaries.
2. The rooms of Tokarsky's letter of 31 August 1996 [Tok96, Figure 3] occur
   in the catalogues: Figure 3(b) is pinched Type 2 and Figure 3(a) is
   partition Type 5.
3. Thomson's rooms [Thomson, 2001]: the room with a square hole is pinched
   Type 4, the room with a triangular hole is pinched Type 2, and the 24-gon
   is T24-012.
4. Further published rooms in the catalogues: Castro's 24-gon [Castro] is
   T24-003, Tokarsky's 24-gon [Tok96, Figure 2] is T24-008, Tokarsky's
   rectilinear room [Tok95, Figure 9] is S34-001, and Tokarsky's room with
   a post and 18 sides is post Type 3.
5. Rooms with one source on the 45-45-90 tiling: the pinwheel is the only
   type with 12 sides, and the three types with 13 sides do not contain it.
"""
from pathlib import Path
import copy
import importlib.util
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CENSUS = HERE / 'hole_free_census'
HOLES = HERE / 'rooms_with_holes'
spec = importlib.util.spec_from_file_location('validate_census', CENSUS / 'validate_census.py')
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)

negative_controls = []
for stem, args in [('tri_two_T28_n25', ('tri', 11, 28, 25)),
                   ('square_two_T22_n34', ('square', 7, 22, 34))]:
    summary = json.loads((CENSUS / (stem + '_summary.json')).read_text())
    rows = json.loads((CENSUS / (stem + '_rooms.json')).read_text())
    assert v.check_completed_summary(summary, rows, *args) in (77, 35)
    cases = []
    s = copy.deepcopy(summary); s['records'][1]['pair'] = s['records'][0]['pair']; cases.append(('duplicated_pair', s))
    s = copy.deepcopy(summary); s['budget'] -= 1; cases.append(('wrong_budget', s))
    s = copy.deepcopy(summary); s['nmin'] = 1; cases.append(('restricted_lower_count', s))
    s = copy.deepcopy(summary); s['complete'] = False; cases.append(('incomplete', s))
    s = copy.deepcopy(summary)
    record = next(r for r in s['records'] if r['counts'])
    record['counts'][next(iter(record['counts']))]['rooms'] += 1
    cases.append(('wrong_saved_room_count', s))
    for name, bad in cases:
        try:
            v.check_completed_summary(bad, rows, *args)
        except AssertionError:
            negative_controls.append(stem + ':' + name)
        else:
            raise AssertionError('Invalid census summary was accepted: ' + name)

def cycle(poly):
    p = list(map(tuple, poly))
    return min(tuple(w[i:] + w[:i]) for w in (p, p[::-1]) for i in range(len(w)))

# Coordinates transcribed from Figure 3(b) of the letter.
outer = [(-2,0),(-1,1),(0,1),(0,2),(1,1),(1,0),(2,0),(2,-1),
         (3,-1),(4,-2),(3,-2),(3,-3),(2,-4),(2,-3),(1,-3),(0,-2),
         (0,-1),(-1,-1),(-1,0)]
inner = [(0,-2),(1,-2),(1,-1)]
assert set(outer) & set(inner) == {(0,-2)}
pinched = json.loads((HOLES / 'pinched_rooms.json').read_text())
matches = []
for r in pinched['representatives']:
    for f in v.symmetries(((0,0),(2,-2))):
        if cycle([f(p) for p in outer]) == cycle(r['outer']) and cycle([f(p) for p in inner]) == cycle(r['inner']):
            matches.append(r['class'])
assert len(set(matches)) == 1, 'The room of Figure 3(b) must occur in the pinched catalogue.'

# Thomson's room with a square hole; the contact point (0,-2) lies on a straight wall.
thomson_outer = [(-2,0),(-1,1),(0,1),(0,2),(1,1),(1,0),(2,0),(2,-1),(3,-1),(4,-2),
                 (3,-2),(3,-3),(2,-4),(2,-3),(1,-3),(0,-2),(-1,-1),(-1,0)]
thomson_hole = [(0,-2),(0,-1),(1,-1),(1,-2)]
thomson_matches = sorted({r['class'] for r in pinched['representatives'] for f in v.symmetries(((0,0),(2,-2)))
                          if cycle([f(p) for p in thomson_outer]) == cycle(r['outer'])
                          and cycle([f(p) for p in thomson_hole]) == cycle(r['inner'])})
assert thomson_matches == [4], thomson_matches
thomson_tri_outer = [(-2,0),(-1,1),(0,1),(0,2),(1,1),(1,0),(2,0),(2,-1),(3,-1),(4,-2),
                     (3,-2),(3,-3),(2,-4),(2,-3),(1,-3),(1,-2),(0,-2),(-1,-1),(-1,0)]
thomson_tri_hole = [(0,-2),(0,-1),(1,-1)]
thomson_tri_matches = sorted({r['class'] for r in pinched['representatives'] for f in v.symmetries(((0,0),(2,-2)))
                              if cycle([f(p) for p in thomson_tri_outer]) == cycle(r['outer'])
                              and cycle([f(p) for p in thomson_tri_hole]) == cycle(r['inner'])})
assert thomson_tri_matches == [2], thomson_tri_matches

# Figure 3(a), with the partition removed from the outer boundary.
partition_outer = [(-2,0),(-1,1),(0,1),(0,2),(1,1),(2,1),(2,2),(3,1),
                   (3,0),(4,0),(3,-1),(2,-1),(2,-2),(1,-1),(0,-1),(0,-2),(-1,-1),(-1,0)]
partition = [(1,1),(1,0)]
posts = json.loads((HOLES / 'post_rooms.json').read_text())
partition_matches = []
for r in posts['catalogues']['20_partition']['representatives']:
    for f in v.symmetries(((0,0),(2,0))):
        if cycle([f(p) for p in partition_outer]) == cycle(r['outer']) and {f(p) for p in partition} == set(map(tuple,r['partition'])):
            partition_matches.append(r['class'])
assert len(set(partition_matches)) == 1, 'The room of Figure 3(a) must occur in the partition catalogue.'

# Hole-free rooms with two sources at (0,0) and (4,0), and the 18-sided post room.
catalogue = json.loads((ROOT / 'data/hole_free_catalogue.json').read_text())['rooms']
published = {
    'castro_1997_24gon': [(-1,0),(-2,0),(-1,1),(0,1),(0,2),(1,1),(2,1),(2,2),(3,1),(4,2),(4,1),(5,1),
                          (6,0),(5,0),(5,-1),(4,-2),(4,-1),(3,-1),(3,0),(1,0),(1,-1),(0,-1),(0,-2),(-1,-1)],
    'tokarsky_1996_figure2_24gon': [(-2,0),(-1,1),(0,1),(0,2),(1,1),(1,0),(3,0),(3,1),(4,2),(4,1),(5,1),(5,0),
                          (6,0),(5,-1),(4,-1),(4,-2),(3,-1),(2,-1),(2,-2),(1,-1),(0,-1),(0,-2),(-1,-1),(-1,0)],
    'thomson_2001_24gon': [(-2,0),(-1,1),(0,1),(0,2),(1,1),(1,0),(3,0),(3,1),(4,2),(4,1),(5,1),(6,0),
                          (5,0),(5,-1),(4,-1),(4,-2),(3,-1),(2,-2),(2,-1),(1,-1),(0,-2),(0,-1),(-1,-1),(-1,0)],
    'tokarsky_1995_figure9_rectilinear': [(-1,0),(-2,0),(-2,1),(-1,1),(-1,2),(0,2),(0,1),(1,1),(1,0),(3,0),(3,1),
                          (4,1),(4,2),(5,2),(5,1),(6,1),(6,0),(5,0),(5,-1),(6,-1),(6,-3),(5,-3),(5,-2),(4,-2),
                          (4,-1),(3,-1),(3,-2),(2,-2),(2,-1),(1,-1),(1,-2),(0,-2),(0,-1),(-1,-1)],
}
published_ids = {}
for name, poly in published.items():
    ids = sorted({r['id'] for r in catalogue for f in v.symmetries(((0,0),(4,0)))
                  if r['corners'] == len(poly) and cycle([f(p) for p in poly]) == cycle(r['polygon'])})
    published_ids[name] = ids
assert published_ids == {'castro_1997_24gon': ['T24-003'], 'tokarsky_1996_figure2_24gon': ['T24-008'],
                         'thomson_2001_24gon': ['T24-012'],
                         'tokarsky_1995_figure9_rectilinear': ['S34-001']}, published_ids
post18 = [(-2,0),(-1,1),(0,1),(0,2),(1,1),(2,1),(2,2),(3,1),(3,0),(4,0),(3,-1),(2,-1),(2,-2),(1,-1),(0,-1),(0,-2),(-1,-1),(-1,0)]
post18_types = sorted({r['class'] for r in posts['catalogues']['18']['representatives'] for f in v.symmetries(((0,0),(2,0)))
                       if cycle([f(p) for p in post18]) == cycle(r['loops'][0])})
assert post18_types == [3], post18_types

# Rooms with one source. With 12 or 13 sides such a room has no flat points
# and as many tiles as sides (Corollary 2.6 and Lemma 2.4 of the paper).
spec_rs = importlib.util.spec_from_file_location('room_search', CENSUS / 'room_search.py')
rs = importlib.util.module_from_spec(spec_rs)
spec_rs.loader.exec_module(rs)
grid = rs.Grid('tri', (-15, 16, -15, 16))
group = rs.transforms([(0,0)])
pinwheels = grid.search([(0,0)], 12, 12, 12)[0][12]
rooms13 = grid.search([(0,0)], 13, 13, 13)[0][13]
assert len(pinwheels) == 2 and len({rs.canonical(grid, S, group) for S in pinwheels}) == 1
assert len(rooms13) == 24 and len({rs.canonical(grid, S, group) for S in rooms13}) == 3
assert all(P & S != P for P in pinwheels for S in rooms13)

result = {'passed': True, 'invalid_summaries_rejected': len(negative_controls),
          'negative_controls': negative_controls,
          'letter_1996_figure3b_pinched_type': matches[0],
          'letter_1996_figure3b_contact_point': [0,-2],
          'letter_1996_figure3a_partition_type': partition_matches[0],
          'thomson_2001_square_hole_pinched_type': thomson_matches[0],
          'thomson_2001_triangular_hole_pinched_type': thomson_tri_matches[0],
          'published_hole_free_rooms': {k: v_[0] for k, v_ in published_ids.items()},
          'tokarsky_post_room_18_sides_type': post18_types[0],
          'one_source_rooms': {'12_sides': {'rooms': 2, 'types': 1},
                               '13_sides': {'rooms': 24, 'types': 3, 'containing_pinwheel': 0}}}
(ROOT / 'validation').mkdir(exist_ok=True)
(ROOT / 'validation/consistency_checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2))
