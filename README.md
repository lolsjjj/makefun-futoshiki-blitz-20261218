# Futoshiki Blitz — Fastest Inequality Grid Solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/lolsjjj/makefun-futoshiki-blitz-20261218/rank.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/lolsjjj/makefun-futoshiki-blitz-20261218/reward.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Solves batches of Futoshiki puzzles (N×N Latin square, N = 4..8, with
inequality clues between cells, unique solution) as fast as possible in
pure Python 3.13, standard library only. Reads the batch from
`/input/<id>.in`, writes the solved grids to `/output/<id>.out`
(also reads stdin / writes stdout when run by hand for the sample check).

## Algorithm

- **Bitmask domains**: each cell's candidate set is an int with bit *v*
  set iff value *v* is still possible.
- **Queue-driven propagation** over cells whose domain just shrank:
  - a singleton cell eliminates its value from all row/column peers;
  - inequality bounds are carried through empty cells — for `a < b`,
    `a` is trimmed below `max(b)` and `b` above `min(a)`, iterated
    along inequality chains by the work queue;
  - rows/columns that changed (tracked as a dirty-unit bitmask, so
    untouched units are never rescanned) are swept for **hidden
    singles** with a once/twice mask trick, and — once a puzzle proves
    it needs real search (40 branch nodes) — **naked pairs** that lock
    two values out of the rest of the unit.
- **Branching**: minimum-remaining-values cell choice, tie-broken by
  inequality degree; values tried ascending; domain list copied per
  branch (at most 64 ints).
- Fast integer parsing (`map(int, data.split())`) and single-join output.

The hidden-single sweep is the big win over plain bound propagation:
on a self-generated batch of 32 minimal-clue 8×8 puzzles (several with
0–1 givens and 38–45 inequalities) it cuts search nodes by roughly
50× versus the same solver without it.

## Benchmarks (local, in-process solve+parse+format)

- Public practice file (31 mixed puzzles): ~15 ms
- Public edge file (9 puzzles): ~3 ms
- 30 self-generated minimal-clue puzzles, sizes 4–8, hidden-test style:
  ~13 ms
- 32 minimal-clue 8×8 puzzles with few/no givens and many inequalities
  (deliberately harder than a calibrated test file): ~0.50 s total,
  worst single puzzle ~0.18 s — against a 1.9 s per-file cap

Correctness was checked against the three public examples, against
known solutions of generated minimal-clue puzzles (uniqueness verified
by an independent counter), and by brute-force enumeration on random
4×4 puzzles.

## License

MIT — see [LICENSE](LICENSE).
