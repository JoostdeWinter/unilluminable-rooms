# Unilluminable rooms: minimal examples, classifications and exceptions

J. C. F. de Winter and George W. Tokarsky, 31 October 2026

**Paper:** [unilluminable_rooms.pdf](https://github.com/JoostdeWinter/unilluminable-rooms/raw/main/unilluminable_rooms.pdf) (direct download) or [view on GitHub](unilluminable_rooms.pdf) (LaTeX source: [unilluminable_rooms.tex](unilluminable_rooms.tex))

**Follow-up paper:** [A decagon with two mutually invisible interior points](mirror-decagon/) (23 December 2026)

## Abstract

A room with mirrored walls can contain two points that are mutually invisible: no light ray from one reaches the other. Tokarsky built the first polygonal examples by tiling a room with reflected copies of a triangle and making every tile vertex of certain kinds a corner of the room. We study the smallest rooms of this kind, which we call lattice rooms. Their interior tile vertices of the remaining kind, the sources, are invisible and pairwise mutually invisible. On the tiling by isosceles right triangles, a hole-free lattice room with a source has at least 12 sides, and the pinwheel is the only one with 12 sides; on the square tiling the least number is 16, again attained by a single room. A hole-free lattice room with two sources has at least 24 sides on the first tiling and at least 34 on the square tiling; up to congruence there are 12 such rooms with 24 sides, 89 with 25 sides and 14 with 34 sides. A single absorbing post, a single partition, or a single hole that touches the outer boundary at one point lowers the least number of sides for two sources to 18, 20 and 22 (21 if sides are counted as maximal straight segments); two and three posts give 17 and 16 sides, and a hole that does not touch the outer boundary gives 26. We list all smallest rooms in each case. Rooms assembled from *n* modules have exactly 12*n* sides and *n* sources, and a hole-free lattice room with three or more sources has at least 36 sides. We also give rooms in which some tile vertices need not be corners: 27-sided rooms on the tiling by triangles with angles 30°, 60° and 90°, which are smallest in their class and form 15 types, a nonagon with three mutually invisible corners, and a 42-sided room in which a rotation through 180° takes the place of a corner. Finally, in a ring of three trapezoids a light ray leaves a corner and returns to it, although that corner is invisible in a single trapezoid. Several classifications rely on exhaustive computer searches made finite by the bounds proved here; programs and exact coordinates accompany the paper.

## Contents

| File or folder | Description |
|---|---|
| `unilluminable_rooms.pdf` | The paper |
| `unilluminable_rooms.tex`, `Fig01.png` to `Fig19.png` | LaTeX source and figures |
| `code/` | Programs for the searches, constructions and figures |
| `data/` | Coordinates of the room catalogues of Appendix A |
| `validation/` | Output of the last run of the checks |
| `mirror-decagon/` | Follow-up paper on the decagon, with its supplement and source archive |
| `run_checks.py`, `requirements.txt` | Script that reruns the checks, and the optional Python packages |
| `README.txt` | Detailed description of the code and data |
| `SHA256SUMS.txt` | Checksums of all files |

## Rerunning the checks

The standard checks need Python 3 and Node.js and take about a minute:

```
python run_checks.py
```

To repeat the long exhaustive searches as well (28 checks, about 13 minutes on our computer):

```
python run_checks.py --full-census
```

Both commands need only the Python standard library and Node.js. The packages in `requirements.txt` are needed only to redraw the figures or to run the optional programs, such as the independent check with the OR-Tools constraint solver.

## How the paper was made

From the acknowledgements of the paper: The proofs were generated and the draft of this paper was written with GPT-6 (OpenAI), and the draft was checked and rewritten with Claude Opus 5.5 (Anthropic). This work was done under the guidance of the authors from March 2026 onwards, and earlier versions of these models were used as well.

## Citation

de Winter, J. C. F., & Tokarsky, G. W. (2026). *Unilluminable rooms: Minimal examples, classifications and exceptions* [Preprint]. https://github.com/JoostdeWinter/unilluminable-rooms
