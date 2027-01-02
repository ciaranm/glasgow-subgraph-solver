# Proof logging

The solver can emit a machine-checkable certificate of its answer, verifiable with
[VeriPB](https://gitlab.com/MIAOresearch/software/VeriPB). This document covers which option
combinations are supported, how to run it, and the current known limitations. The encoding follows
the constraint-programming-to-pseudo-Boolean approach from the project's papers (see the
[README references](../README.md#references)); for the cleanup status of the open bugs see
the [GitHub issues](https://github.com/ciaranm/glasgow-subgraph-solver/issues).

## What it produces

Passing `--prove NAME` writes two files:

- `NAME.opb` — the pseudo-Boolean **model**: an OPB encoding of the problem instance (one set of
  Boolean variables per CP variable, injectivity constraints, adjacency constraints, …).
- `NAME.pbp` — the **proof log**: the sequence of VeriPB rules justifying every inference,
  backtrack, and the final conclusion.

You then check the pair with VeriPB:

```shell session
$ veripb NAME.opb NAME.pbp
```

The model also declares a `preserved:` set — the assignment variables — unless
`--pattern-symmetries` or `--target-symmetries` is used, so the proof's solution count is in terms of the high-level mapping rather
than any auxiliary encoding variables.

Useful companion flags:

- `--verbose-proofs` writes extra `*` comment lines into the log, for tracing.

## Supported option combinations (homomorphism / subgraph isomorphism)

Proof logging for `glasgow_subgraph_solver` is currently incompatible with a number of the solver's
"extra" features. Requesting `--prove` together with any of these throws an
`UnsupportedConfiguration` (see `gss/homomorphism.cc`, the guard block near the top of
`solve_homomorphism_problem`):

| Requires | Because |
| --- | --- |
| a single thread (no `--parallel`, `--threads 1`) | proof logging is not thread-safe yet |
| no less-than / occurs-less symmetry constraints | not yet logged |
| unlabelled graphs (no vertex or edge labels) | labels are not yet encoded |

Counting with `--split-components` logs no solutions. It needs `--split-statement`, writes
a counting statement as it searches, and ends with `output EQUIENUMERABLE FILE` against the
tagged formula that `count_statement --opb` writes for the statement. See
[split-counting.md](split-counting.md).

`--sample-solutions` changes nothing in a proof, which is still of the whole enumeration or count.
VeriPB has no conclusion that says how some of the solutions were picked. The solver does check
each solution in the sample against the graphs, as it does any other.

`--pattern-symmetries order` changes the variables before the search, so that after that, the names
and labels that `Proof` gives are not those of the model. Ask it for them, instead of building them.
See [symmetry-handling.md](symmetry-handling.md#counting-proofs-by-ordering-the-pattern). Otherwise,
`--pattern-symmetries` and `--target-symmetries` derive their deletions with the dominance rule, which makes the proofs
different in four ways. See [symmetry-handling.md](symmetry-handling.md#proofs).

- The steps go to `NAME.pbp.steps` first, and `NAME.pbp` is only written at the end, because it
  begins with an order that depends on everything the search refuted. `RefutationOrder` renumbers
  the constraints as it copies them. It knows which numbers are constraints in each rule that a
  decision proof uses, and throws on any other rule, so **a new rule has to be added there**.
- Nogoods stay out of the core.
- The model has no `preserved:` set, and a solution is logged by `sol`, not `solx`.
- So `cake_pb_iso` cannot check them, since its own encoding has a preserved set. `cake_pb` can,
  given our OPB.

Every label is defined once: `Proof` throws if a model row or proof line reuses one. VeriPB
itself would let a later line take a label over, silently changing what every later citation
of it means.

`--staged` is supported, with or without `--count-solutions`: the supplemental graphs are derived
mid-proof at the level-0 restart boundary, and an instance that concludes in the cheap first round
emits no supplemental derivations at all. Counting with restarts is supported too (see below for why
a restart cannot make an enumeration proof over- or under-count).

Injective and non-injective proofs support supplemental graphs, distance-3 (`--distance3`),
neighbourhood degree sequences, and clique-size constraints (`--cliques`), on both loopless and
loopy instances.

Local injectivity (`--locally-injective`) is encoded by *neighbourhood*-injectivity constraints
(`@linj`): for each pattern vertex `v` and target `t`, at most one of `v`'s neighbours maps to `t`
(its closed neighbourhood if `v` has a self-loop). The degree, NDS and exact-path-graph derivations
use these in place of the global injectivity constraints — wherever those derivations would sum "at
most one pattern vertex maps to this target", local injectivity instead sums "at most one of the
neighbours of some `v` maps to this target", which is exactly what the argument needs (the relevant
pattern vertices are all neighbours of `v`). For the exact-path (distance-2 supplemental) graphs:
dropping the "`q` maps to `t`" term uses the neighbourhood-injectivity of a common neighbour of `p`
and `q` (both are in its neighbourhood), and the insufficient-paths pigeonhole uses the
neighbourhood-injectivity of `p` (the intermediate vertices are all neighbours of `p`). Loopy
instances fall back to plain adjacency + local-injectivity propagation, with the degree/NDS/exact-path
filters disabled ([issue #58]), so those derivations only run loopless. Distance-3 and `--k4` shape
graphs are only built under full injectivity, so they never arise under local injectivity.

[issue #58]: https://github.com/ciaranm/glasgow-subgraph-solver/issues/58

Loops used to be incompatible with supplemental graphs ([issue #56], now fixed). The adjacency
constraint keeps the target's self-loop term (so a loop→loop mapping satisfies the model, see
[issue #49]), but that term is a stray when the constraint is summed into a pseudo-Boolean
derivation. So before any such derivation, `HomomorphismProofs::derive_loop_fixed_adjacencies` derives the
loop-cancelled form of each loop-bearing adjacency constraint — `~x_p_t` together with the neighbours of `t` other
than `t` itself, which follows from the constraint plus injectivity on `t` — and the degree,
supplemental-graph and distance-3 pols sum *that* in its place. The induced encoding additionally
forbids a non-loopy pattern vertex from mapping to a loopy target (the `q == p` case of induced
non-edge preservation), which the model previously left out.

With `--induced` and a pattern and target of the same size, the mapping is a bijection, and the
degree and NDS rules demand equality rather than an inequality ([issue #122]). Where `t` has more
neighbours than `p` in the original graph, `p` has more non-neighbours than `t`, and the induced
non-adjacency rows send them to distinct non-neighbours of `t` (`incompatible_by_non_degrees`). The
supplemental graphs and NDS use the **inverse mapping**, which is itself an induced injective
mapping when the sizes are equal, and run the usual pigeonholes on it:

- *Surjectivity* `@sur<z>`: every target vertex has a preimage, one `pol` of every `@al1` row and
  every `@inj` row but `z`'s.
- *Reverse adjacency* `@rev<p>_<t>_<z>`, for `z` a neighbour of `t`: if `p` is at `t`, `z`'s preimage is a
  neighbour of `p`. One `rup`: every other non-neighbour of `p` is at a non-neighbour of `z`, by its
  induced non-adjacency row, and then surjectivity on `z` is unit.
- *Reverse supplemental rows*, derived at a scratch level when a removal needs them: if `p` is at
  `t`, `u`'s preimage is in `P_g(p)`, for `u` in `T_g(t)`. For an exact-path graph this is
  `emit_exact_path_graph` with reverse adjacency rows in place of adjacency rows and `@am1` and
  `@inj` swapped; for distance 3, a chain of reverse adjacency rows along a shortest path.
- The degree and NDS pigeonholes over those, with `@am1` in place of `@inj`
  (`incompatible_by_reverse_degrees`, `incompatible_by_reverse_nds`).

The surjectivity and reverse adjacency rows are kept and shared. This covers undirected graphs and
the exact-path and distance-3 graphs; on directed graphs (which need the in-edge rows), and for the
distance-2, k4 and extra shape graphs, an exact removal is still unproved.

[issue #122]: https://github.com/ciaranm/glasgow-subgraph-solver/issues/122

The induced non-edge constraint (for non-adjacent `p`, `q`: if `p` maps to `t` then `q` maps to a
non-neighbour of `t`) takes the *full* set of non-neighbours of `t`, including `t` itself when `t`
has no self-loop. Under full injectivity `q` cannot share `t` with `p`, so leaving `t` out was
harmless; under local injectivity `p` and `q` may both map to a loopless `t`, and since `t` is not
adjacent to itself that is a legitimate induced non-edge, so the model has to keep `t` in the set.

[issue #56]: https://github.com/ciaranm/glasgow-subgraph-solver/issues/56

Directed patterns are supported, with every option above ([issue #129], [issue #130]). A row is a
vertex's out-neighbours, and the OPB has, besides `@adj_p_t_q` for each arc `p -> q` (`x_p_t`
implies `q` is at an out-neighbour of `t`), an **in-edge row** `@inadj_p_t_q` for each arc
`q -> p`: `x_p_t` implies `q` is at an in-neighbour of `t`, and induced, for each `q` with no arc to
`p`, that `q` is at a vertex with no arc to `t`. These follow from the out-edge rows and the
exactly-one constraints, so they change no solution; they are in the model because the searcher
propagates both ways along an arc, and deriving each one would cost more than stating it. They are
keyed in `AdjacencyProofLines` by the slot `in_edge_slot`.

The supplemental derivations follow the arcs:

- An exact-path graph's row of `p` holds `q` when there are enough walks `q -> b -> p`, so its
  derivation steps backwards through the in-edge rows, and its "insufficient paths" pigeonhole
  crosses with the out-edge rows. Distance-3 rows follow walks forwards, so their path finding
  asks for `out(p) ∩ in(q)` ([issue #74]). Neither subsumes the other when directed, since they
  point opposite ways.
- The directed searcher removes `c` from `dom(v)` when `P_g(v)` contains an assigned `w`, which
  needs a row whose antecedent is `(v, c)`. So each supplemental row `(g, p, q, t)` also has a
  **transposed** row, keyed `(transposed(g), q, p, t)`: `x_q_t` implies `p` is at a `u` with `t`
  in `T_g(u)`. It is derived the same way with the directions swapped, and emitted lazily like
  the others.
- A directed pattern can put `p` in its own supplemental row from cycles alone, which degrees do
  not rule out. A degree or NDS failure that counts such a `p` among its own neighbours, against a
  target vertex not in its own row, is proved from the cycles: more two-cycles through `p` than
  through `t` (`incompatible_by_cycles`), or, for distance-3, a three-cycle through `p` when `t`
  is on no closed walk of length three (`incompatible_by_three_cycle`).
- A derived distance-3 row lets a vertex stay at `t`, which an undirected pattern makes harmless
  but a directed one does not, so the directed degree and NDS pigeonholes add injectivity on `t`.
  Under local injectivity the "`q` is not at `t`" step of an exact-path derivation cannot be
  cancelled, so `t` stays in the row's values.
- The clique colour bound treats an arc either way as an edge.

[issue #74]: https://github.com/ciaranm/glasgow-subgraph-solver/issues/74
[issue #129]: https://github.com/ciaranm/glasgow-subgraph-solver/issues/129
[issue #130]: https://github.com/ciaranm/glasgow-subgraph-solver/issues/130

Assumptions (`--assume p=t`) are unchecked assertions, using VeriPB's `a` rule, and are the first thing
in the proof:

```
% assuming G maps to 1
a 1 xG_1 >= 1 ;
```

They are deliberately not in the OPB file, which stays a faithful encoding of the two graphs, and they
make VeriPB begin its verdict with `s UNDER ASSERTIONS` in place of `s VERIFIED`, along with a warning.
That is the honest description of the result: "no mapping" or "28 solutions" holds only if the
assumptions do, and someone reading the proof can see exactly which they were. No other line is needed
for them, because the at-most-one-value constraint propagates the vertex's other values away.
(`--shape` also writes assertions, so under both options a verdict depends on more than the assumptions.)
The kernel format has no assertions, so an assumed proof cannot go through the CakePB pipeline below:
VeriPB will elaborate it, with a warning, and `cake_pb_iso` then rejects it. `--branch-first-on` and
`--branch-assigning-first` only change the order of the search, and need nothing in the proof.

A minimal worked example:

```shell session
$ ./build/glasgow_subgraph_solver --induced --no-supplementals --no-clique-detection --no-nds \
    --prove myproof --format lad pattern target
$ veripb myproof.opb myproof.pbp
```

Clique and maximum-common-subgraph proof logging also exist (`CliqueParams::proof_options`,
`CommonSubgraphParams::proof_options`), and the common-subgraph reduction extends a clique proof
internally.

### The clique-detection shortcut

When the pattern is a simple clique K_k, `CliqueShortcutStep` peels the target down to its
(k-1)-core (repeatedly removing any vertex with fewer than k-1 neighbours left, with or without a
proof, so the search is the same either way) and hands the core to the clique solver in decision
mode. Its proof still checks against the unchanged homomorphism OPB.
`HomomorphismProofs::prepare_clique_shortcut` sets this up before the clique solver starts:

- For each target vertex t, a fresh variable `used_t` (prefix extended if it would collide with an
  assignment variable), reified by two `red` steps as *exactly* the number of pattern vertices
  mapped to t: `~used_t + sum_p x_p_t >= 1`, and `used_t + sum_p ~x_p_t >= k`. The second needs
  "at most one pattern vertex on t". Under full injectivity that is `@inj`. Otherwise the shortcut
  only runs on a loopless target, and it is derived: each pair `~x_p_t \/ ~x_q_t` is RUP from
  `@adj` (p and q are adjacent, and t is not its own neighbour) and `@am1`, then the usual
  pairwise-to-at-most-one `pol`, so k^2/2 lines per target vertex.
- Each peeled vertex t, in removal order: for each pattern vertex p, a `pol` of the `@adj_p_t_q`
  and the second reification line of every neighbour of t, after which `~x_p_t` is a RUP (p -> t
  needs k-1 used neighbours, and fewer than that are left), then `~used_t`. These RUPs are hinted
  (`@am1_p`, the `~used` units of neighbours already peeled, and `@inj_t` if t has a loop).
- The clique objective `sum_{t in core} used_t >= k`, as one `pol` of every `@al1`, every second
  reification line and every peeled vertex's `~used_t`.
- The clique solver's non-edge clauses `~used_a \/ ~used_b` are not in the model, so they are
  derived on first use (`Proof::ensure_non_edges`), at level 0 so no `wiplvl` takes them away. A
  colour bound asks for the pairs inside its colour classes. Just before the clique solver branches
  on v it asks for the pairs between v and every candidate the branch rules out, because the
  backtrack nogood from that branch is a RUP that needs them. A non-edge comes from k
  "neighbourhood" lines for one endpoint a, derived once and reused for every b:
  `k ~x_p_a + sum_{b not in N[a]} ~used_b >= |{b not in N[a]}|`. Each is one `pol` of the
  first reification lines of those b, `@adj_p_a_q + @am1_q` for every other q, `@am1_p`, and
  literal axioms for the terms that do not cancel. Given those lines, `used_b` falsifies every
  `x_p_a`, which falsifies `used_a`, so the clause is RUP, hinted with exactly those k + 1 lines.
  (Unhinted, each of these RUPs propagated over a database that grows with every neighbourhood
  line, and checking went quadratic: 182 s rather than 19 s on one LV instance.)

The cost to watch is the neighbourhood lines: each names every non-neighbour of a, so a vertex
costs about k * n, and on a large sparse target whose core is most of the graph that is roughly
k * n^2 overall. That is the price of the clique proof's non-edge clauses, which the standalone
clique model simply lists. The peeling is what keeps the common case, a large sparse target with
a small or empty core, cheap.

The clique solver's own colour bounds and backtracks then run over the `used_t` variables exactly
as in a standalone clique proof. Its `solx` and conclusion are suppressed
(`CliqueParams::proof_concluded_by_caller`): the shortcut logs the mapping it found as a `solx`
over the assignment variables, or concludes `UNSAT` if the search was complete.

## Conclusions

The proof ends with one of the following conclusions, depending on what the solver was asked and
whether the search completed:

| Run | Outcome | Conclusion |
| --- | --- | --- |
| decision | a mapping found | `SAT` (the mapping is logged with one `solx`) |
| decision | no mapping, search exhausted | `UNSAT` |
| counting / enumeration | search exhausted | `ENUMERATION_COMPLETE <n>` |
| counting / enumeration | stopped early (timeout or `--solution-limit`) | `ENUMERATION_PARTIAL <n>` |

Each solution is logged with the `solx` rule at the *top* proof level, so the blocking constraint it
introduces survives the `wiplvl` cleanup of the search subtree on backtrack — this is what keeps the
solution count sound. VeriPB checks the claimed count `<n>` against the number of `solx` rules.

Each backtrack nogood is moved into the core (`core id`); on backtracking out of a level, the blocking
constraints (and the now-subsumed deeper core nogoods) recorded at that level are checked-deleted
(`del id`), re-deriving by RUP from the subsuming nogood, and the nogood itself is deleted when we
backtrack past its own level. This matters most for counting, where the per-solution blocking
constraints would otherwise accumulate and make the proof linear in the number of solutions; deleting
them keeps it linear in the search *depth* instead.

A restart (including the staged-solving transition) abandons the tree without backtracking out of
it, so the core nogoods on the current branch are still tagged at search levels. Left there, the
next `wiplvl` would wipe them, and wiping a core constraint is an *unchecked* deletion, after which
VeriPB refuses any later `solx` ([issue #106]). So at a restart each one is copied to level 0
(`pol <id>`), the copy is put in the core, and the original is checked-deleted.

This is also what makes counting across a restart sound. Each solution's `solx` blocking constraint
is at the top level, so it outlives the restart, and the restart-resumption nogood for each fully
explored sibling is derived at level 0 (`rup`, from those blocking constraints and the copied core
nogoods). The restarted search therefore cannot reach a solution it has already logged, and the
number of `solx` rules VeriPB counts is the number of solutions the solver reports. Proof logging
used to refuse counting with restarts, and staged counting, until the #106 fix was in and this had
been checked empirically (fuzzing with a restart after every backtrack, and real-instance proof
sweeps under Luby restarts and staging).

## Current status and known limitations

- **Refutation (UNSAT) proofs verify.** Proving that *no* mapping exists works end to end with
  VeriPB 3.0.2 (`s VERIFIED UNSATISFIABLE`).
- **Solution, counting and enumeration proofs verify**, including loop-preserving mappings. Decision
  proofs conclude `s VERIFIED SATISFIABLE`; counting/enumeration proofs conclude
  `s VERIFIED {COMPLETE,PARTIAL} ENUMERATION OF n SOLUTIONS`. The adjacency constraint keeps the
  target self-loop term in its neighbour sum, so a loop→loop solution satisfies the model (this was
  [issue #49], now fixed).
- **Enumeration proof size is linear in the search depth.** Each solution's `solx` blocking
  constraint is checked-deleted once we backtrack out of the level it was found at, by moving the
  subsuming backtrack nogoods into the core (see above). This depends on an upstream VeriPB fix to a
  `core id` monotonicity bug ([issue #59]); an earlier attempt was reverted while that bug was open.

- **Supplemental derivations are emitted lazily, and only the strongest per head.** The adjacency
  constraints for the supplemental graphs nest (`distance3` ⊇ `exact-path-1` ⊇ `exact-path-2` …,
  same head), so only the set-minimal one per head is derived; anything that needs an elided one
  re-derives it as a one-step weakening and deletes it again. On top of that, the kept derivations
  are not emitted during model build but *materialised on first use* — a root degree/NDS read, an
  assignment of `p → t`, or a forward-check removal of `t` from `dom(p)` — so a head search never
  touches is never derived. Together these cut the proof by roughly 2–3x on supplemental-heavy
  configurations, with the OPB and the search tree unchanged. The reasoning for why deferral is
  admissible where omission is not, and the maintenance obligation it creates, is in
  [preprocessor-refactor.md](preprocessor-refactor.md#lazy-supplemental-emission). Pass
  `--no-proof-supplemental-subsumption` to emit everything, for studying the effect.

[issue #49]: https://github.com/ciaranm/glasgow-subgraph-solver/issues/49
[issue #59]: https://github.com/ciaranm/glasgow-subgraph-solver/issues/59
[issue #106]: https://github.com/ciaranm/glasgow-subgraph-solver/issues/106

## Verifying with the CakePB checker

The proof can also be checked end to end by the formally verified CakePB checker, `cake_pb_iso`.
VeriPB *elaborates* the user-friendly proof down to a kernel subset, checking it against cake's own
OPB encoding (which it derives directly from the LAD files); `cake_pb_iso` then checks that
elaborated proof:

```shell session
$ ./build/glasgow_subgraph_solver --format lad --no-clique-detection --prove myproof pattern target
$ cake_pb_iso pattern target > myproof.cakeopb
$ veripb myproof.cakeopb myproof.pbp --elaborate myproof.core.pbp
$ cake_pb_iso pattern target myproof.core.pbp
```

This checks the solver's proof against cake's own (independently, formally verified) OPB encoding
rather than the solver's, giving an end-to-end formally verified result.

## Tests

The `ctest` suite includes proof-verification tests (registered only when `veripb` is on the
`PATH`): they run a solver with `--prove` on small instances and check the proof with VeriPB. Each
test states the exact feature combination it exercises (the harness adds no flags of its own), so
between them they trigger every conditional proof-writing path: refutation, decision, complete and
partial enumeration; the supplemental-graph, distance-3, neighbourhood-degree-sequence and
clique-size derivations; the clique and common-subgraph solvers; and loop-preserving instances. See
`src/CMakeLists.txt` and `test-instances/verify_proof.bash`.

If `cake_pb_iso` is found (point CMake at it with `-DCAKE_PB_ISO_EXECUTABLE=/path/to/cake_pb_iso`),
the suite additionally registers `cake_*` tests that run the whole verified pipeline above, including
loop cases. See `test-instances/verify_cake_pipeline.bash`.

```shell session
$ ctest --preset release -R proof
```

### Coverage

To check that the tests actually trigger each conditional path in the proof-writing code, build with
the `coverage` preset and run the `coverage` target, which runs the suite under `gcov` instrumentation
and reports branch/decision coverage of `gss/innards/proof.cc` (requires `gcovr`):

```shell session
$ cmake --preset coverage && cmake --build --preset coverage
$ cmake --build build-coverage --target coverage   # writes build-coverage/proof-coverage.{txt,html}
```

CI runs this and fails if the coverage regresses, so a new conditional proof feature has to arrive
with a test that triggers it. (The one path no test currently reaches is the connected-clique
connectivity backtrack, `backtrack_from_binary_variables`.)
