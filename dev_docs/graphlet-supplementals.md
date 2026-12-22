# Graphlet supplemental graphs

Experimental, and off by default. This document says what the graphs are, how one is chosen,
how its rows are proved, how it is tested, and what a full benchmark run found, which is
small gains some of the time: the reason it is opt-in.

## The graphs

A *copy* of a graphlet is a set of edges forming a connected graph on three or four vertices:
a path of three vertices, a triangle, a star or path of four, a paw (a triangle with a
pendant), a four-cycle, a diamond (a four-cycle with one chord), or a 4-clique. A copy
relates the two vertices at each pair of its positions, as **E** if the positions are adjacent
in the graphlet and **N** if they are not. The graph `graphlet_<type>_<kind>_c<C>` relates two
distinct vertices that are related as `<kind>` by at least `C` copies of `<type>`.

An injective homomorphism, induced or not, maps distinct copies to distinct copies, and keeps
how each copy relates the pair, so the relation is preserved, and it can be used as a
supplemental graph exactly as the exact-path graphs are: its degrees, NDS and adjacency
filter domains. `path3_N_cC` *is* exact-path graph `C`, so selection never picks one that is
already built. Copies are edge sets, so automorphisms do not matter: pattern and target count
them the same way. Loops play no part: copies are made of loop-free edges, which an injective
mapping keeps loop-free.

It needs full injectivity, as `--shape` does: under local injectivity two vertices of a copy
can share an image. It also needs both graphs undirected, because the builder and the proof
read adjacency rows as symmetric; see `supports_graphlet_graphs` in
`innards/homomorphism_traits.hh`.

## Options

- `--graphlet-graph NAME` (repeatable; `HomomorphismParams::graphlet_graphs`) adds a named
  graph, such as `paw_E_c2` or `path4_N_c1`. Refused where it is not supported, and for a
  name that does not parse.
- `--graphlets` (`HomomorphismParams::graphlets`) picks at most one graph by sampling, below.
  Where graphlet graphs are not supported it does nothing, silently, like `--k4`.
- `--graphlet-samples N` (default 64) is how many pattern and target vertices it samples.

All three are hidden options.

## Choosing one by sampling

`graphlets::select` in `innards/homomorphism_model.cc` samples up to 64 pattern and 64
target vertices, works out each sampled vertex's degree in every candidate graph (every type,
both kinds, thresholds 1, 2, 3, 4 and 8), and for each candidate counts the sampled `(p, t)`
pairs whose degree check it would fail but which the original-graph and exact-path degree
checks pass. The candidate that removes the most such pairs is built.

Copies of a pair are counted from neighbourhood bitsets (`PairCounter`): any connected set of
three or four vertices containing `a` and `b` has a third vertex `x` in `N(a) ∪ N(b)`, and
given `a`, `b` and `x` the fourth vertex falls into one of seven classes by its adjacency to
them, each counted with a popcount or a list walk, whichever is cheaper.

Three guards keep it from costing more than it saves. They are rough estimates in word
operations from the sampled degrees, with constants tuned on the benchmark sets:

- if counting every relation would cost more than 3×10⁶ operations (about 30 ms), only the E
  relations are counted (their partners are neighbours, not everything within distance 3),
  and if that is still too much, nothing is done;
- a candidate whose build would cost more than 10⁶ operations is not considered;
- nothing is built if the best candidate removes fewer than 2% of the sampled pairs that the
  default checks leave (the extra stat says `gated`).

The extra stats `graphlet_selected` (the graph's name, or `none`, `gated` or `over_budget`),
`graphlet_select_seconds` and `graphlet_build_seconds` say what happened.

## Proofs

`HomomorphismProofs::prove_graphlet_graph` registers a lazy derivation for each row the
search might use: for `q` in `P_g(p)` and any `t`, `p → t` implies `q → u` for some `u` in
`T_g(t)`. No extension variables and no assertions. A row is derived as follows.

1. Confine `q` to a region around `t`: `t`'s neighbourhood by an adjacency row if `p` and `q`
   are adjacent, else two hops through a common neighbour, else three (an N pair of a
   four-vertex graphlet is at most three apart).
2. For each `u` in the region but not in `T_g(t)`, refute `p → t ∧ q → u`
   (`graphlet_lemma`). `t` and `u` have `m < C` target copies, and `p` and `q` have at least
   `C ≥ m + 1` pattern copies, so take `m + 1` of them. In each copy, an *anchor* is an extra
   vertex with the most copy edges to the pair: there is one, of weight 2, or two of weight 1,
   so every copy weighs 2. An injective mapping takes a copy anchored at `x` to a distinct
   target copy anchored at `x`'s image, with the same weight.
   - Each pattern anchor `x` can only go to `Z(x)`, the common neighbourhood of the images of
     its neighbours among `p` and `q`, less `t` and `u`: a `pol` of adjacency rows,
     at-most-one and injectivity, then an `ia` clause.
   - For four-vertex graphlets, an image `z` in `Z(x)` is cancelled when the copies anchored at
     `x` cannot all be completed there: their other extras `y` are confined in the same way
     given `x → z`, and an inner pigeonhole over those images, with injectivity, fails.
   - The outer pigeonhole over the anchors then fails: they weigh `2(m + 1)`, and the
     images that remain can take at most `2m`.
3. `u = t` is cancelled by injectivity on `t`.

Two cases are not proved, so under proof logging nothing is built in them:

- **Exact degrees** (induced, with pattern and target the same size). The exact degree rule
  would need reverse rows for the graphlet graph, as the exact-path graphs have.
- **Deferred builds.** A prototype selected and built at a restart, once the time spent was
  small next to the time so far. It gained nothing over selecting up front, and was dropped.

The builder and the proof each have their own table of graphlet types, deliberately, so that
a slip in either shows up as a proof that does not verify.

## Testing

- `graphlet_test.cc`: every relation at thresholds 1 and 2, and sampled selection, on random
  loopless and loopy instances, plain and induced, must give the same count as a run without
  them; graphlet graphs are refused where they are not supported, and bad names are refused.
- `test-instances/graphlet_proof_sweep.bash` (with VeriPB): every relation at thresholds 1 to
  3, and sampled selection, on random loopless and loopy instances, plain, induced, counting
  and staged. Each proof must verify, each answer must match a run without graphlet graphs,
  and some rows must actually be derived in each family. On directed instances, named graphs
  must be refused, and selection must build nothing and verify.
- `option_sweep_test.cc` has a `graphlets` column.

Planting a bug in the builder (the target side built with threshold `C + 1`) fails both
tests. Planting one in the proof (one pattern copy too few) makes sweep proofs fail to verify.

During development, a longer fuzz checked about 5,000 proofs with VeriPB, about two thirds of them
on loopy instances, including a sanitizer build and directed and mixed-directedness instances.
None was rejected.

## Benchmark results

Run on 22 December 2026, with a 1000 s limit: decision on 16,029 undirected instances, and
split-staged counting on 1,408 synthetic ones. Base against `--graphlets`, in one binary.
There were no disagreements.

| | Base | `--graphlets` |
|---|---|---|
| decision, solved | 15,831 | 15,834 |
| decision, PAR1 | 227,784 s | 224,831 s (−1.3%) |
| counting, solved | 965 | 965 |
| counting, PAR1 | 468,935 s | 468,884 s |

- **Decision:** the three extra instances are ones that base times out on and `--graphlets`
  solves in milliseconds (LV-g34-g37, LV-g36-g49, largerGraphs-g41-g60-normed).
- **Geometric mean runtime ratio:** 1.008 over instances where either run took at least
  100 ms. By how long base took:

  | Base runtime | Ratio |
  |---|---|
  | under 0.1 s | 1.34 (selection costs a few ms) |
  | 0.1 to 1 s | 1.04 |
  | 1 to 10 s | 0.92 |
  | 10 to 100 s | 0.98 |
  | 100 s and more | 0.64 |

- **By family:** LV 0.45, synthetic 0.88, images 1.11, meshes 1.07.
- **Graphs built:** 3,906 instances built one, most often `paw_E_c1`. Selection took a median
  of 3.5 ms, and at most 34 ms.
- **Counting:** neutral.

With a graphlet graph, proofs were 0.9 to 2.6 times the size on seven benchmark instances,
and VeriPB took 0.6 to 1.5 times as long.

## Not done

- Reverse rows, so that the exact degree rule can use graphlet graphs under proof.
- Directed graphs: the copies would need orientations, both in counting and in the proof.
- Any gain for counting.
- Smarter budgets. Most of what is lost on easy instances is the fixed cost of selection.
