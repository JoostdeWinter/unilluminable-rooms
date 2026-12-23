# A decagon with two mutually invisible interior points

J. C. F. de Winter and George W. Tokarsky, 23 December 2026

**Paper:** [A-Mirror-Decagon-v10.pdf](https://github.com/JoostdeWinter/unilluminable-rooms/raw/main/mirror-decagon/A-Mirror-Decagon-v10.pdf) (direct download) or [view on GitHub](A-Mirror-Decagon-v10.pdf)

**Supplement:** [A-Mirror-Decagon-v10-Supplement.pdf](https://github.com/JoostdeWinter/unilluminable-rooms/raw/main/mirror-decagon/A-Mirror-Decagon-v10-Supplement.pdf) (direct download) or [view on GitHub](A-Mirror-Decagon-v10-Supplement.pdf)

**LaTeX source, code and data:** [A-Mirror-Decagon-v10-Source.zip](https://github.com/JoostdeWinter/unilluminable-rooms/raw/main/mirror-decagon/A-Mirror-Decagon-v10-Source.zip)

## Abstract

We construct a simple decagon with mirrored walls and two mutually invisible interior points, lowering the upper bound from 22 sides to 10. The proof uses the Euclidean algorithm and can be checked by hand. Four copies of a pentagon form the decagon. Other arrangements give an example for every side count above ten. The decagon has exactly one such pair. An exact computation shows that twenty reflections suffice for all other pairs of distinct interior points and that this bound is sharp.

## Rerunning the checks

Extract `A-Mirror-Decagon-v10-Source.zip` and run this command from the root of the extracted archive:

```
python replay.py
```

It needs Python 3.9 or later with only the standard library, and takes about 15 seconds. The `README.md` in the archive describes the other checks, the second implementation and the browser page with 310 rooms (`supplement/Mirror-Rooms.html`).

## How the paper was made

From the acknowledgements of the paper: The authors used OpenAI's ChatGPT (GPT 6.3 Astra) for the constructions, proofs, code and manuscript. Anthropic's Claude (Opus 5.6) wrote a second implementation, found the sharp local bound of five for the fixed room and supplied the example and covering certificate proving the sharp bound of twenty.

## Citation

de Winter, J. C. F., & Tokarsky, G. W. (2026). *A decagon with two mutually invisible interior points* [Preprint]. https://github.com/JoostdeWinter/unilluminable-rooms/tree/main/mirror-decagon
