# Option compatibility

Which combinations of solver options are legal, which are quietly turned off, and which are
simply untested. For what the options *do* see the [README](../README.md); for proof logging's
own restrictions see [proof-logging.md](proof-logging.md), which this file does not duplicate.

This exists because the answer used to be spread across four places — the proof guard block in
`homomorphism.cc`, the throws in `solve_homomorphism_problem`, the predicates in
`innards/homomorphism_traits.cc`, and the conditions on the individual pipeline steps — and
none of them said what the others did. Six wrong answers were found in one sitting by writing
the combinations down and trying them (#91 to #97).

## Three kinds of "no"

A combination that does not work can fail in three quite different ways, and telling them
apart matters:

1. **Refused.** `UnsupportedConfiguration` is thrown, the caller sees a message. Used where
   carrying on would give a wrong answer and there is no sensible fallback.
2. **Silently disabled.** The option is accepted and then ignored, because the filtering it
   asks for is not sound here. This is what the traits layer does, deliberately: `--cliques`
   is a hint, and honouring it where it is valid while dropping it where it is not is more
   useful than refusing the whole run. The cost is that nothing tells you it happened —
   `--record-filter-activations` is the way to see it, and the sweep's golden table records
   it as a `vacuous` cell.
3. **Untested.** Nothing stops you and nothing checks you. The list is at the end.

## What is refused

| Combination | Message |
|---|---|
| `--staged` with threads | Staged solving requires sequential search, use `--threads 1` |
| threads without restarts | Threaded search requires restarts |
| proof logging with threads | Proof logging cannot yet be used with threads |
| proof logging with less-constraints | …with less-constraints |
| proof logging on a labelled pattern | …on labelled graphs |
| more than 8 graph pairs (`--n-exact-path-graphs` too large, with `--distance3` and `--k4`) | Supplemental graphs won't fit in the chosen bitset size |
| a cycle in the `--pattern-less-than` constraints | Pattern less than constraints form a loop |
| `--split-components 0` | Splitting into components needs a limit of at least 1 |
| `--split-components` without counting | Splitting into components needs `--count-solutions` |
| `--split-components` with `--print-all-solutions` or `--solution-limit` | …cannot print them or stop at a limit |
| `--split-components` with proof logging, without `--split-statement` | Proof logging with splitting into components needs a counting statement |
| `--split-components` with `--locally-injective` | Splitting into components cannot be used with local injectivity |
| `--split-statement` without `--split-components` | `--split-statement needs --split-components`, or from the library, A counting statement needs splitting into components |
| `--split-table-limit` without `--split-components`, or `--split-pair-limit` or `--split-waste-percent` without `--split-table-limit` | …needs…, or from the library for the first, A limit on the tables of splits needs splitting into components |
| `--split-components` with `--induced` | …cannot be used with induced mappings |
| `--split-components` with threads or restarts | …needs a sequential search without restarts |
| `--split-components` with less-constraints | …cannot be used with less-constraints |
| `--split-components` with `--decomposition` | `--split-components cannot be used with --decomposition` |
| `--sample-solutions` without counting (the command line turns it on) | Sampling solutions needs `--count-solutions` |
| `--sample-solutions` with `--solution-limit` | …needs every solution to be counted… |
| `--sample-solutions` with `--decomposition` | Sampling solutions cannot be used with decomposition |
| `--sample-seed` without `--sample-solutions` | `--sample-seed needs --sample-solutions` |
| `--pattern-symmetries skip` or `--target-symmetries skip` when counting | Counting with symmetries has to delete… |
| either as `delete`, when counting, with `--prove` | Proof logging cannot be used when counting with symmetries by deleting |
| either as `delete`, when counting, with restarts, `--staged` or threads | …needs a sequential search without restarts or staging… |
| either as `delete`, when counting, with `--split-components` | …by deleting cannot be used with splitting into components |
| either when counting, with `--print-all-solutions`, `--solution-limit` or `--sample-solutions` | …does not visit every solution… |
| `--target-symmetries order` | Only the pattern's symmetries can be used by ordering |
| `--pattern-symmetries order` when not counting, or not injective, or with `--target-symmetries` | …is only for counting, …needs injectivity, …cannot be used with the target's symmetries |
| `--pattern-symmetries order` with `--prove`, without `--split-statement` | …needs a counting statement |
| either with `--assume` | …which are not symmetric |
| either with less-constraints | …cannot be used with less-constraints |
| one of them `delete` and the other `skip` | …cannot be used in different ways |
| a vertex that does not exist in `--assume`, `--branch-first-on`, `--branch-assigning-first`, or a less-constraint | No vertex named … |

## What is silently disabled

Every row here is a predicate in `innards/homomorphism_traits.{hh,cc}`, which is the single
place to look. `has_loops` means *either* graph has a self-loop.

| Filter | Enabled only when | Because |
|---|---|---|
| exact-path graphs | supplementals on, not non-injective, not (locally injective and loops) | #58 |
| distance-2 graph | supplementals on, no exact-path graphs, not (locally injective and loops) | as above |
| distance-3 graph (`--distance3`) | supplementals on, fully injective | |
| k4 graph (`--k4`) | supplementals on, not non-injective, not (locally injective and loops), **neither graph directed** | #97 |
| extra shape graphs (`--shape`) | supplementals on, fully injective | #99 |
| degree and NDS | not non-injective, not (locally injective and loops) | #58 |
| degree and NDS *exactly* | induced, equal sizes, fully injective | a bijection is forced only then; proved by running the degree and NDS arguments on the inverse mapping (#122) |
| whole-instance degree sequence | fully injective | |
| clique-size constraints (`--cliques`) | fully injective, **or** no loops | #91 |
| …on supplementals | fully injective, **or** locally injective with no loops and neither graph directed | #91 |
| clique detection (`--clique-detection`) | not counting, no assumptions, and fully injective **or** a loopless target | #94 |
| dropping useless supplemental graphs | not degree and NDS *exactly*, and not clique-size constraints on supplementals | with exact degrees, a dominated graph can still remove a value; the clique searches are bounded |
| nogood recording | `--staged`, or the restart schedule might restart; and not `--split-components` | nothing consults a nogood without a restart; splitting is proved and cached without them (split-counting.md, Staging) |

Two conditions recur, and it is worth seeing why they are the same argument twice. Both the
clique-size filter and the clique reduction need k pattern vertices to reach k *distinct*
target vertices. Injectivity gives that outright. So does a loopless target, because a
homomorphism cannot collapse two adjacent vertices onto one image without that image carrying
a self-loop — which is why these survived so long without the premise being stated, and why
adding a loop to a test instance is worth doing (`test-instances/small` and `large` have one).

The supplemental graphs need a *different* premise, and `--cliques-on-supplementals` needs
both. Adjacency in the distance-2 graph means "within distance two", and two such vertices may
share an image in a perfectly loopless target — `build_exact_path_graphs` sets that graph's
diagonal precisely so that propagation allows it. Undirected, two such vertices have a common
neighbour, so local injectivity forces them apart. Directed, they are only the two ends of a walk, and
it does not.

Once the supplemental graphs are built, any that can remove nothing the others would not is
dropped: its pattern side is emptied, so it gives no adjacency constraint, no degree or NDS
filtering, and nothing for dom/wdeg's failure weights to count. Those are a graph whose pattern
side is empty; one whose pattern side is empty but for the diagonal, when the original graph's
degrees already remove what that leaves; with injectivity, one whose target side is complete;
and one that another dominates, with every pattern row a subset of the other's and every
target row a superset. The argument is in `HomomorphismModel::_drop_useless_supplementals`.
Undirected, an exact-path graph c is in the second case whenever no two pattern vertices have
c common neighbours, which the pattern alone shows, so those graphs are not even allocated
(`exact_path_graphs_needed`), and their target sides are never built.
Search under `--variable-ordering dom` is then unchanged, but dom/wdeg can differ, since a pair
adjacent only in a dropped graph no longer counts as constrained. The dropped graphs are in the
`supplemental_graphs_dropped` statistic.

## The pipeline steps' own guards

The concluding steps in `homomorphism.cc` each have conditions that are not in the traits
layer, because they are about the shape of the instance rather than about an option:

- **`PatternBiggerThanTargetStep`** needs a non-shrinking (fully injective) mapping.
- **`TargetLoopShortcutStep`** needs non-injective, non-induced, an unlabelled pattern, a
  loopy target, no assumptions, and no counting or enumeration callback.
- **`CliqueShortcutStep`** needs `can_use_clique()`, a pattern that `is_simple_clique()`
  accepts — no labels, no loops, not directed — and a target that is neither directed (#93)
  nor loopy-with-induced.

`is_simple_clique()`'s list is exactly what the clique solver's view of a graph leaves out: it
has no notion of a label, a loop, or an edge direction. Anything else handed to that solver
needs the same check.

One ordering used to be load-bearing and is no longer: `TargetLoopShortcutStep` runs before
`CliqueShortcutStep` and used to be what kept the clique reduction away from the non-injective
loopy case. An API caller that set an enumerate callback without `count_solutions` skipped the
first step and reached the wrong answer, so `can_use_clique()` now states the premise itself
(#94). Do not reintroduce reasoning of the form "the earlier step catches it".

## Assumptions and branching lists

`--assume` restricts domains at the root, so it goes with every filter and every mode that works
by narrowing domains. What it does not go with is anything that reaches an answer without looking
at them, and a new shortcut has to ask about `HomomorphismParams::assumptions`:

- the two shortcut steps above that can find a mapping are skipped. `PatternBiggerThanTargetStep`
  is not, since a refutation still holds when there is more to satisfy;
- `--decomposition` does not remove isolated pattern vertices, which might have an assumption of
  their own. It also does not if there is a `--branch-first-on`, because its reduced pattern
  does not carry the vertex names over, so a name would find the wrong vertex;
- the assumptions are applied after the domain filters rather than before, so that the degree
  eliminations which an NDS proof cites are all made.

Assumptions that contradict the graphs, injectivity, or one another are not an error. There are
simply no solutions.

`--branch-first-on` comes ahead of the variable-ordering heuristic, and `--branch-assigning-first`
ahead of both value saving and the value-ordering heuristic. Neither affects which answers are
right, so they combine with everything, including threads, though there every thread follows the
same lists.

## What an instance means when the two graphs disagree

The model is directed if **either** graph is, and reads its label-ness off the **pattern**:
`HomomorphismModel`'s constructor branches on `pattern.has_edge_labels()`, and builds the
target's label tables only when the pattern has labels at all. The semantics:

- An **undirected graph is a digraph with both arcs**. A directed pattern arc may therefore be
  mapped onto an undirected target edge, and an undirected pattern edge needs *both* arcs
  present in a directed target (and, induced, an undirected non-edge needs neither).
- **Labels are pattern-driven.** An unlabelled pattern ignores the target's labels entirely,
  which is the sensible reading — an unlabelled pattern vertex matches anything — but it does
  mean a labelled target is silently unlabelled when the pattern says nothing.

Directedness used to follow the pattern alone, and an undirected pattern then took the
undirected propagation path, which reads one target row per pattern edge and so checks only
one of its two arcs: before that was fixed, an edge into a directed three-cycle had three
"solutions", each of which the verifier rejected. A builder that reads rows has the same
problem whichever graph is asymmetric, which is why the k4 guard asks whether either graph is
directed (#97); `ProcessedGraphsData::directed` now answers that question for everything.

Mixed instances are not swept: every family in the sweep and the random oracle gives the
pattern and the target the same shape. The fixed tests in `homomorphism_test.cc` cover an
undirected pattern into a directed target.

## What the sweep covers

`gss/option_sweep_test.cc` is a pairwise covering array over seventeen option columns, times
nineteen instance families (loops × directed × vertex labels × edge labels, plus a clique
pattern, a pattern bigger than its target, and an equal-sized pair). Its reference is the same
instance solved with the filtering off, and it checks that satisfiability and — where
observable — the solution count are unchanged, and that any mapping it gets back verifies.

Structure is a multiplier rather than another column on purpose. Pairwise over options alone
would not catch #58, which needs local injectivity *and* loops *and* supplemental graphs
together; multiplying gives strength 3 for every (option, option, graph property) triple,
which is the shape of every condition in the table above. The known-dangerous triples
— each filter alone, against each injectivity mode — are added explicitly on top, because
whether the array happens to try a filter in isolation is otherwise an accident of how the
greedy construction came out.

`gss/random_homomorphism_test.cc` is the other half: a brute-force oracle over the problem
axes, exhaustively, on instances small enough to enumerate every function between them.
Metamorphic testing cannot catch a bug the baseline shares, which is exactly why that test
stays separate rather than being folded in. A second case there does the same with random
assumptions, branching lists, filters and search options all at once, which is where those are
tested instead of in the sweep.

Not covered, and worth deciding on separately:

- **Threads.** Nondeterministic, so a cell's outcome would not be reproducible.
- **Proof logging.** Much slower, needs VeriPB, and covered separately by
  `test-instances/random_proof_sweep.bash`.
- **`--shape`.** Each shape is its own graph file, so it does not fit a covering-array column,
  and every pair of vertices costs a child search, so it is slow. `extra_shapes_test.cc` has a
  fixed instance for each of the three ways it went wrong (#99): it saw an orientation of each
  directed pair chosen by vertex numbering, it saw only one end-to-end orientation of a shape
  that is not symmetric in its ends, and it had no injectivity guard. It now embeds the shape in
  the underlying undirected loopless graph, in both orientations, and only under full
  injectivity. Under anything weaker the images of two shape vertices can collide, even in a
  loopless target: a locally injective mapping can fold a four-vertex path so that its two
  ends meet, and then the target pair is no pair at all.
- **Timed restarts.** Wall-clock dependent.
- **`--decomposition`** (`sip_decomposer`), the clique solver and the common-subgraph solver:
  different top levels, each with its own option space.
- **`--solution-limit`**, which deliberately returns an incomplete search.
- **`--split-components`**, which `random_homomorphism_test.cc` checks against plain counting
  in every family, injective and non-injective, instead, with the filters at their
  defaults. It refuses local injectivity.
- **`--pattern-symmetries`** and **`--target-symmetries`** are not columns, because when counting they are refused with
  restarts, staging and skipping, which would leave many of the rows testing nothing. (`order` is not, but is only for counting injective mappings.) A second case in
  the same file runs every row with each way of using them that it allows, and `random_homomorphism_test.cc` has instances whose
  graphs are made to be symmetric.
- **Mixed instances**, as above.

## The golden table

`gss/option_sweep_golden.tsv` records, for every (configuration, family) cell, whether it came
out `ok`, `unsupported` or `diverges`, and whether any optional filter actually removed
anything (`active`) or the cell was vacuous. A divergence fails the build whatever the table
says; what the table adds is that a *newly* unsupported or *newly* vacuous cell shows up as a
reviewable diff rather than as nothing at all. About two cells in five are vacuous, which
is not a defect: a filter with nothing to do on a family, or one the traits layer switched off,
is exactly what the activation column is there to make visible.

After reviewing a diff:

```shell
GSS_SWEEP_REGENERATE=1 ./build/option_sweep_test
```

`GSS_SWEEP_INSTANCES=n` raises the instances per cell from the default four, for hunting; in
that mode the activation column is read as a floor, since extra instances can wake a filter up
but never silence one. A thousand per cell takes about half a minute, and was clean once #97 was
fixed.

A table that only reproduces on the machine that made it would be worse than no table, so two
things are deliberate and worth keeping if you add a family or a column. The instance generator
uses raw `rng()` arithmetic and integer percentages: `std::mt19937` is specified exactly, but
`std::uniform_real_distribution` is not, and libstdc++ and libc++ consume the generator
differently. And the activation reading comes from a probe solve with the value ordering forced
to `None`, because `Biased` — the default — and `Random` drive the search from
`std::uniform_int_distribution` and `std::shuffle`. The *answers* do not depend on search
order, which is why no outcome ever differed between platforms; how much each filter removes
along the way does.
