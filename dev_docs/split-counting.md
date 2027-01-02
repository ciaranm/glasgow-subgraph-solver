# Counting by splitting into components

`HomomorphismParams::split_components` (the hidden `--split-components S`) counts solutions
without multiplying out independent parts of the pattern, inside the ordinary search. With
`--split-statement FILE`, it writes a counting statement as it goes, in the format of
[counting-statements.md](counting-statements.md). With `--prove` too, it proves that the
instance has exactly as many solutions as the statement's tagged formula, so a count is
certified by one VeriPB check (see [Proofs](#proofs)). Either way, the statement is also a
compressed form of the solutions themselves (see
[The statement as the solutions](#the-statement-as-the-solutions)).

## A worked example

The pattern is a triangle A B C and a pentagon V W X Y Z, joined by the edge C–D, the square
D G U H, and the edge U–V. The target has 17 vertices:

```
pattern: A-B A-C B-C C-D D-G D-H G-U H-U U-V V-W W-X X-Y Y-Z Z-V
target:  5-6 5-7 6-7 2-6 2-7 2-17 1-2 1-3 1-4 2-4 3-4 3-8 3-12 3-14 8-9 9-10 8-10
         10-11 11-12 8-12 4-13 13-17 13-14 14-15 15-16 16-17
```

Counting non-induced injective maps, the whole instance has 56 solutions. Take the part of
the search where G is at 1 and H is at 4, which has 28 of them.

**The node.** D is adjacent to both G and H, so it must go to a common neighbour of 1 and 4,
which is 2 or 3, and so must U. Every path from the triangle's side of the pattern to the
pentagon's went through G or H, so the unassigned vertices now fall into two components,
A B C D and U V W X Y Z. Only injectivity ties them together.

**Each component on its own.** Each is searched from the node's domains:

| Component | Choice | Solutions |
|---|---|---:|
| A B C D | D at 2: C at 6, with A and B at 5 and 7, or C at 7, with A and B at 5 and 6 | 4 |
| A B C D | D at 3: C at 8, with A and B at 9 and 10 | 2 |
| U V W X Y Z | U at 3: V at 8 or 12, round the cycle 8–9–10–11–12 either way, or V at 14, round 14–13–17–16–15 either way | 6 |
| U V W X Y Z | U at 2: V at 17, round 17–13–14–15–16 either way | 2 |

Multiplying 6 by 8 would give 48, but some of those combinations use a target vertex twice.

**The clash set and footprints.** The triangle's component can only reach 2, 3, 5–10, and the
pentagon's only 2, 3 and 8–17, so only 2, 3, 8, 9 and 10 can ever clash: these are the *clash
set*. The ones of those that a solution uses are its *footprint*, and each component gets a
table of how many solutions have each footprint. The four triangle solutions with D at 2 all
have footprint {2}, because 5, 6 and 7 are out of the pentagon's reach, so they are one entry
with a count of 4. Combining is a sum of products over the pairs that do not clash:

| Triangle | Count | Pentagon | Count | Clash | Product |
|---|---:|---|---:|---|---:|
| {2} | 4 | {2} | 2 | 2 | 0 |
| {2} | 4 | {3, 8, 9, 10} | 4 | | 16 |
| {2} | 4 | {3} | 2 | | 8 |
| {3, 8, 9, 10} | 2 | {2} | 2 | | 4 |
| {3, 8, 9, 10} | 2 | {3, 8, 9, 10} | 4 | 3, 8, 9, 10 | 0 |
| {3, 8, 9, 10} | 2 | {3} | 2 | 3 | 0 |
| | | | | | 28 |

Nothing is subtracted, and every number is a sum of products of counts of solutions. (The
solver's own tables also tell apart which vertex is at which member of the clash set, so they
can have more entries than this: see [What it does](#what-it-does).)

**The statement.** The solver splits a little later than this: at this node it branches on
C first, which fixes D and U by propagation, and then splits. Its counting statement, as
`count_statement --render` writes it, is:

```
root [28] = (G->1 H->4) * one of
  | (C->6 D->2 U->3) * n2 * n18  [12]
  | (C->7 D->2 U->3) * n18 * n24  [12]
  | (C->8 D->3 U->2 V->17) * {A B} = {9 10} * (W X Y Z) in {(13 14 15 16) (16 15 14 13)}  [4]
n2 [2] = {A B} = {5 7}  [2]
n18 [6] = (V W X Y Z) in {(8 9 10 11 12) (8 12 11 10 9) (12 8 9 10 11) (12 11 10 9 8)
    (14 13 17 16 15) (14 15 16 17 13)}  [6]
n24 [2] = {A B} = {5 6}  [2]
```

`C->8` is one assignment, and `{A B} = {9 10}` is A and B at 9 and 10 in either order, so two
ways. The last alternative is the table's row worth 4. The first two, 12 each, are its rows
worth 16 and 8, regrouped by where C goes. `n18` is written once and used twice, since with
C at 6 or at 7 the pentagon's component faces the same subproblem, so the statement is a DAG
rather than a tree.

The files are `test-instances/split/worked_example_*.csv`, the `pinned` pair fixing G and H
by vertex labels. `test-instances/split_worked_example.bash` (ctest `split_worked_example`)
checks the count and the rendering above, and `split_proof_sweep` checks the whole
instance's proof. To run it by hand, with the value ordering fixed, since the default one is
random and differs between standard libraries, and the variable ordering fixed too, so that
the example does not move when the default heuristic changes:

```shell session
$ ./build/glasgow_subgraph_solver --count-solutions --value-ordering none --variable-ordering dom --split-components 1000 \
    --split-statement pinned.stmt --format csv test-instances/split/worked_example_pinned_{pattern,target}.csv
$ ./build/count_statement --render --format csv --pattern test-instances/split/worked_example_pinned_pattern.csv \
    --target test-instances/split/worked_example_pinned_target.csv pinned.stmt
```

Labelled instances cannot be proof-logged, so for a proof run the whole instance, as in
[Proofs](#proofs).

## What it does

At each search node, the unassigned pattern vertices fall into connected components of the
pattern (edges in either direction join a component). Every constraint between an assigned
and an unassigned vertex has already been propagated into the domains. So the solutions
below the node are the combinations of one solution per component that satisfy the
constraints between components.

(Less than constraints from `--pattern-symmetries order` join components, just as edges do.)

Without induced mappings or occurs-less constraints, those constraints are only injectivity: a
pair of vertices in different components may not share an image. Under non-injectivity
there are none at all, and the components' counts just multiply. Call a pair that could
share an image, because its domains intersect, a *clashing pair*. The *clash set* is the
target vertices that could be shared like this: those in the domains of vertices from at least
two components, together with the clash set of any enclosing split. It depends on the domains,
not on the solutions.

A split counts each component on its own, and combines the counts:

- **Footprints.** Each component is searched on its own, by the same searcher, from the
  node's domains. Rather than one count of its solutions, the search builds the component's
  *table*, which is how many solutions it has with each *footprint*: the members of the
  clash set that the solution uses. The solver holds a footprint as an image for each of the
  component's vertices that could take a member of the clash set, with −1, which clashes
  with nothing, for an image outside it. So it also tells apart solutions that use the same
  members of the clash set at different vertices.
- **Combining.** The tables are combined one component at a time: a sum of products over
  pairs of footprints that do not clash. The combined footprint keeps only the images that a
  later component could still clash with.
- **Order.** Components are searched smallest first, by the product of their domain sizes,
  and a component with no solutions ends the split at once. So a split whose answer is zero
  costs at most a search of the components up to the empty one, which the plain search
  would also have had to refute.
- **Nesting.** A node inside a component's search can split again, and then its result goes
  into the enclosing component's table rather than the count. So the clash set includes the
  enclosing split's, whose members are part of the footprint at every level.

There is no inclusion–exclusion and no subtraction, so every number in the computation is a
sum of products of counts of solutions. Nor are there any new models or solver calls. A
component is searched with the model, the supplemental graphs and the propagation the plain
search already has. The supplemental graphs stay sound inside a component: they are implied
by the original constraints, and any combination of component solutions that is a solution
of the whole satisfies them.

## When it splits

A node with at least two components is split if there are at most S possible footprints: the
product, over the unassigned vertices, of one more than the number of members of the clash set
in the vertex's domain. (In a nested split, members that come from the enclosing split are
counted as they were there, even if they have gone from the vertex's domain since.) Every
table the split builds is keyed by a footprint over some of those vertices, so S bounds each
component's table, each intermediate table, and the pairs each combining step looks at.

With `--split-table-limit` a split over S is tried anyway: see
[Trying splits over the threshold](#trying-splits-over-the-threshold).

The number of clashing pairs is the wrong thing to bound. A bound on it allows four nearly
isolated vertices sharing about 4,400 target vertices, whose second combining step looks at
10¹¹ pairs, and on the benchmarks below it ran out of memory on 179 instances and overran
the timeout on 43 more.

Most nodes are not split, but every node has to ask, and on an instance whose unassigned
vertices stay in two components throughout, every node is refused for the same reason. So
the question is answered apart from the split itself, by `worth_splitting`, which finds the
components and counts the clashing vertices and the footprints in one pass over the
unassigned vertices. It works on bare words at the graphs' real widths, since a `SVOBitset`
works on all of its inline words whatever its size, in a workspace kept from one node to
the next, so that a node it refuses allocates nothing. It finds the images a partner of v
could take without looking at pairs: they are v's domain intersected with the images some
other component could take, which are those that at least two components could take, since
all of v's are in its own component's union. Only a split it lets through builds its
components again and lists its clashing pairs.

On the 311 instances of the sweep in [Results](#results) that never split, search the same
number of nodes either way, and take at least 1 s plainly, splitting costs 1.03× (p90 1.07×,
at worst 1.18×).

## Trying splits over the threshold

The number of possible footprints can be a very loose bound: it ignores the edges and the
injectivity inside a component, and counts vertices that end up in free sets. With
`HomomorphismParams::split_table_limit` (the hidden `--split-table-limit`), a split over S is an
*attempt*. It goes ahead, and if it gets too large it is abandoned, and the node branches as if
the split had been refused. S still decides which splits are sure to be made.

Nothing outside a split changes until it hands over its result, so abandoning one is only a
matter of unwinding to it (`SearchResult::SplitTooLarge`). An attempt is abandoned when:

- its tables, with those of the splits inside it, hold more than `split_table_limit` entries;
- one combining step looks at more than `split_pair_limit` pairs of entries;
- it has used up its allowance of work, measured in search nodes and table entries rather than
  time, so that a search can be repeated. Without this, searching a component on its own, without
  the other components' images to prune it, can take far longer than the whole search would, with
  hardly anything in its tables.

A split under S that is inside an attempt is under the attempt's limits too. These keep failed
attempts from costing too much:

- The allowance is whatever is left of `split_waste_percent` of all the work so far, and an attempt
  is only made when at least half of that is left, so attempts get longer as the search does. To
  start it off, the work so far counts as 10^7 more than it is, or about 10^4 nodes. Work in
  an abandoned attempt is wasted, and so is counting the solutions of some components of a split
  when another turns out to have none.
- Below a node whose split was abandoned, the number of footprints has to come at least half way
  down to S, on a log scale, before another attempt.
- The splits that were too large are remembered, under their cache keys.

An abandoned attempt also leaves nothing behind that could steer the search. Its dom/wdeg weights
go, because what they say about a component on its own can be a bad guide to the whole: with
them kept, one instance took ten times as long. So do the results cached inside it, for the
reason in [Taking back an abandoned split](#taking-back-an-abandoned-split). An attempt searches
the component with the branching vertex first, since if a component has no solutions, the
variable ordering may well know which.

The right limit is small. Splits that are worth making have tiny tables, and large tables, even when
they fit in memory, take longer than splitting further down.

## The last vertex

A search node with only one unassigned vertex left, in the whole search or in a component's,
does not branch. Every constraint between that vertex and an assigned one is already
propagated into its domain, and everything splitting refuses is what would not be, so each
value is a solution. The node counts them from the domain: with a table, the members of the
clash set one by one and the rest together under −1. With a counting statement, it writes the
nodes and lines that branching would have, one cube per value, without the propagation. The
searcher reports how often this happens as `last_vertices`. It applies only when splitting,
so plain counting's node counts are unchanged.

A one-vertex component is the commonest case: a split that cuts off a pendant vertex now
costs a pass over its domain rather than a search node per value. A two-vertex component
gets a node per value of one vertex, and each of those counts the other.

On the 15,356 instances of [Results](#results), which predate it, rerun alongside the old
code in the same way, it finishes 13,751 rather than 13,741 (six gen-s and four LV more),
loses none, and every count agrees. Over the 195 instances where it fires and either run
takes at least 1 s, the geometric mean of its time over the old is 0.76: 0.65 on gen-s, 0.80
on LV, 0.90 on gen-m, and 0.95 on si, where it replaces under 1% of the search nodes
(against 12% on gen-s and 17% on LV). The largest gain is gen-s3-LV-g45, from 65 s to 4.7 s.
Over every instance both finish, by the measure of [Results](#results), it is 0.97. Where it
never fires, the cost is counting the unassigned vertices at each node: at most 0.14% more
instructions on the ten instances that looked worst when timed 80 at a time, whose times
agree to within noise when rerun alone. A temporary check, that each value it counts
survives propagation as branching would find it, never failed, over a billion values on
these instances with a 10 s timeout, or on the randomised tests. Mutations of the shortcut
(ignoring the table, treating the clash set as empty, leaving out the −1 remainder, firing
with two vertices left) are all caught by the randomised tests, and giving the proof's entries
the wrong footprints by `split_proof_sweep`.

## Caching

The result of a split depends only on the domains of its unassigned vertices and on which
members of the clash set the enclosing table keeps for each. So it is cached on exactly that,
and so is each component's table. This turned out to matter more than anything else. On
si4_r001_m200.09, 10,373 splits had only 28 distinct subproblems, and 53,002 component searches
had only 51. In a sparse pattern, what is left far from the assigned vertices sees the same
domains whichever way the search got there. This is the component caching of #SAT solvers.

The caches are emptied when they reach about `HomomorphismParams::split_cache_limit` bytes
(1 GiB by default, the hidden `--split-cache-limit`), which can only cost time. Without
this, some instances filled 12 GB in well under the timeout. The searcher reports these
counts:

- `splits` and `nested_splits`;
- `last_vertices` (see [The last vertex](#the-last-vertex));
- `split_cache_hits` and `split_cache_entries`;
- `component_cache_hits` and `component_cache_entries`;
- `split_cache_clears`.

## Interchangeable vertices

Under injectivity, a split's components often include single vertices whose neighbours are
all assigned, several with the same domain: the leaves of a hub, say, once the hub is placed.
Such vertices are interchangeable. Searched and combined one at a time, five of them sharing
nine values make 15,120 entries, one for each way of placing them, and on si2_b06m_m400.07
that was every pair the combining looked at.

So a split first collects its **free sets**: the vertices that are components on their own,
whose images the enclosing table does not need, with the same domain. It keeps some free
sets, largest first, whose domains are pairwise disjoint, and does not search those
vertices. Free sets whose domains overlap a kept one's are searched as ordinary components.
It searches and combines the rest as before, keeping the images that could clash with a
free set's vertices, until the last combining step. There, for each compatible pair, each
kept free set's k vertices take distinct values from its domain less the pair's images. That
is d (d − 1) ⋯ (d − k + 1) ways, for d values left, and none if d < k. The new table is then
keyed only by what the enclosing table needs. Not under non-injective mappings, where nothing
clashes anyway.

A vertex alone in its component has exactly its domain as solutions. Every constraint
between it and the assigned vertices has already been propagated into its domain, and there
is nothing else in the component.

The free sets are placed pair by pair, inside the last combining step, rather than in a step
of their own after it. A separate step would need the last combining step to keep every pair
as its own entry, keyed by the images the free sets need: on gen-s17-LV-g45 that makes
counting 2.6× as long as without free sets, against 1.4× pair by pair. A free set of one vertex is kept too: it gains little for counting, but a
statement gets one node for it rather than one per value.

On the 269 instances of the benchmark families in [Results](#results) that split, against
no free sets:

- si2_b06m_m400.07: counting 0.42 s → 0.06 s, writing the statement 8.5 s → 0.13 s and
  175 MB → 1.4 MB;
- statements, in total: 5.7× smaller in si2_b06, 25× in si2_r01, 14× in si4_r00, 7.5× in
  si6_r00, 1.8× in si2_m4D and 1.2× in LV, where most combining is of components of two or
  three vertices; median per instance 1.06×;
- time: unchanged at the median with and without a statement. Counting is at worst 1.41×
  slower (gen-s17-LV-g45; three instances above 1.1×), and writing the statement is 10%
  faster in total.

## The statement as the solutions

A statement is a DAG of cubes, `and`s whose children have disjoint scopes, and `or`s whose
children are told apart by one pattern vertex: a decision-DNNF. The search writes it so that
its root's objects are the instance's solutions, one each, so it serves as a compressed listing
of them, and since every node knows its count, it answers a lot without being multiplied out.
The proof certifies the count, not which assignments the objects are. That is as for any
VeriPB or CakePB proof: even for a satisfiable decision problem with a witness, the checker
certifies that there is a solution, not what it is, and anything more would have to come
from inside the proof.

`count_statement --render` (`gss/counting_statement_render.hh`) writes a statement for people
to read, as definitions. A node gets a name if it has more than one object and is either
shared or multiplied by another such node. Everything else is multiplied out in place. A shared
node whose name would only be mentioned once, because the alternatives that share it are written
together, goes in place of the mention if it is a single line itself. What all of a definition's
alternatives assign alike is written once in front of them. Alternatives that differ only in their values become a table, and a table
is factored into the product of its projections where it is one, with a block that is every
ordering of one set of values written as `{u v} = {3 4}`, and one that is every way of
giving its vertices distinct values from a larger set as `{u v} distinct in {3 4 5}`. A
`distinct` node is written the same way in place, or as `u in {3 4 5}` for one vertex.
`--pattern` and `--target` give vertex names.

`count_statement --latex FILE` writes the same definitions as LaTeX, to `\input` in a paper. It
needs no packages, and TeX breaks the lines, so it fits any column width. Names are numbered in
the order they are mentioned. How everything looks is in the `\CS...` macros at the top of the file,
and a document can change any of them by defining it first.
`test-instances/split/worked_example_whole.tex` is the worked example, not pinned.

### Sampling

`count_statement --sample-solutions N` picks N different solutions, or all of them if there are not
that many, uniformly at random (`gss/counting_statement_sample.hh`). Each object has a number from 0
to the count less one, and the object with a given number can be read off in one pass down the
statement: an `or` takes the child that the number falls in, going by their counts, and an `and` or
a `distinct` node splits it into one digit for each child or variable. So this picks N different
numbers, and looks those up. As with everything else here, it is objects that are picked, and only
in a statement where each solution has one object, as in all of the solver's, is that the same as
picking solutions.

The solver's `--sample-solutions` does the same with `--split-components`, at the end of the search.
It then needs the statement, so it builds it in memory even without `--split-statement`. The search
is the same, but making the nodes costs time and memory, as writing a statement does. With the same
`--sample-seed`, it gives the same sample as `count_statement` does from the file.

Without splitting, every solution is visited, so the solver keeps a reservoir sample as they go by
(Vitter, "Random Sampling with a Reservoir", 1985). That works wherever counting does, including with
threads, restarts and staging. Either way, the sample comes in a random order, so the first few
are a sample too, and there is none if the search does not finish.

None of this needs a proof, and none of it is part of what checks a count: it reads a
statement that has already been checked for well-formedness. The statement is written the
same, byte for byte, with or without `--prove`. Given the search's order, it is also the same
on every platform: the footprint tables are hash tables, so wherever nodes or proof lines are
written while going over one, it is gone over in order of footprint. The default value
ordering is random, though, and standard libraries turn the same random numbers into different
choices, so for the same statement everywhere, fix it, as with `--value-ordering none`.

For example, si2_b09m_m400.08 has 6,451,200 solutions. Its statement is 4 KB (137 KB before
[sharing nodes](#sharing-nodes)), and the whole of it renders as:

```
root [6451200] = (0->0 1->4 2->15 3->18 ...) * one of
  | (7->137) * {12 16} = {182 329} * {23 25 28} = {86 109 155} * {32 34} = {8 78} *
        {45 49} = {134 186} * {67 69} = {135 188} * {68 71} = {144 279} * {70 73} = {211 307} *
        {47 51 52 54 55} = {156 200 203 235 306} * {78 79} distinct in {37 75 125 177 245 263 266
        321}  [2580480]
  | (7->329) * {12 16} = {137 182} * {23 25 28} = {86 109 155} * {32 34} = {8 78} *
        {45 49} = {134 186} * {67 69} = {135 188} * {68 71} = {144 279} * {70 73} = {211 307} *
        {47 51 52 54 55} = {156 200 203 235 306} * {78 79} distinct in {1 41 90 98 104 216
        284}  [1935360]
  | (7->182) * {12 16} = {137 329} * {23 25 28} = {86 109 155} * {32 34} = {8 78} *
        {45 49} = {134 186} * {67 69} = {135 188} * {68 71} = {144 279} * {70 73} = {211 307} *
        {47 51 52 54 55} = {156 200 203 235 306} * {78 79} distinct in {1 41 46 90 267 371
        374}  [1935360]
```

Sharing can also make a rendering longer. Every ordering of a set of values is only recognised when
it is multiplied out in one table, and when the search finds one a vertex at a time, its nodes for
what is left are shared, and have names.

## Staging

With `--staged`, the first round is the cheap one that staging always does (the original graph
only, no NDS, a small backtrack budget), and it does not split. It counts its solutions one at a
time, and each uses up its budget as a backtrack does. If the round ends within its budget, its
count is the answer, and the supplemental graphs are never built. This is where staging pays: on
instances with no solutions, or only a few, that the cheap round finishes within its budget.
Otherwise it restarts into the second round, which builds them and splits as usual, from the
start.

What the first round counted, the statement nodes it made, and what it wrote to the proof are
all tentative, as an abandoned split's are (see [Taking back an abandoned
split](#taking-back-an-abandoned-split)): they are kept if the round concludes, and taken back
if it restarts. The round gives up before counting or logging the solution that used up its
budget, and what it logged at its own levels goes first, since it can mention the gates that are
about to go. Before this, the first round gave up at its first solution, so a satisfiable
instance always went on to the second round. On si6_b09m_m800.04, which has one solution that
propagation finds, the second round then materialised millions of lazy supplemental rows: a
13 GB proof where 355 MB will do.

The second round resumes from nothing, because splitting never records nogoods
(`might_have_watches`). This is needed, and is not just caution. Splitting relies on every
constraint that involves an assigned vertex being in the domains already, and a nogood with
two or more of its vertices unassigned at a split is not. The first round's nogoods only cut
out non-solutions, so one that goes unenforced does no harm. One that is propagated inside a
component's search does, when it cites a decision above the split: it removes solutions from
the component's table that lead nowhere under that decision, because another component has
no solutions or none that fit, and the table is cached under the component's domains alone.
Where it is used again and that decision was different, those solutions are missing. This is
what clause learning does to component caching in #SAT (Sang et al., "Combining Component
Caching and Clause Learning for Effective Model Counting", SAT 2004), with injectivity as a
further way for a component's solutions to lead nowhere. The component's assumption does not
give that decision either, so the proof would not go through.

It is rare. With nogoods let in, `random_homomorphism_test.cc` still passes, and the first
undercount took about 60,000 random instances to find. `test-instances/split_staged_nogood.bash`
is one of them, from a later search with a fixed value ordering: a tree with 12 vertices in a
target with 18 has 14,890 solutions, and staged splitting with nogoods counts 14,886 with any
first round of 2 to 40 backtracks, and 14,890 if the caches are emptied at every insertion. So
the nogoods are dropped: dropping them costs at most the cheap round's budget. Because a first
round that restarts leaves neither solutions nor nogoods behind, nothing it did is left in the
core, and the proof's ending is the same as without staging. (Staged counting is allowed under
proof without splitting too, since #131, but there the first round's solutions and nogoods do
carry across the restart.)

`random_homomorphism_test.cc` checks staged splitting against the oracle and, with first rounds
of one and four backtracks, against plain counting on the sparse instances, where both rounds
are seen many times, with and without a limit on the tables that the second round's splits
reach, and it requires that some first rounds conclude with solutions. Keeping what a first
round counted before it restarted, or letting it split, fails those checks. `split_proof_sweep.bash` runs all its random instances staged too, half of them with a
first round of one backtrack and half with the default, and half with limits that abandon
splits. It also has a fixed instance that the first round refutes by search.

On the 14,621 pairs of the standard families, without proofs, at S = 10⁶, with a 100 s
timeout, 128 at a time on one machine (`benchmark-results/20261221-staged-stage1`), staged and
unstaged splitting give the same count on every pair both finish. Staged finishes 23 fewer and
21 more; all but two of the 23 take over 30 s unstaged, and the other two are meshes pairs (4 s
and 13 s). Of the 13,544 both finish:

- the first round concludes on 2,673: 2,413 with no solutions, mostly images and meshes, and
  260 with between 1 and 80, mostly si. They take 62 s in all against 230 s, with a geometric
  mean of 0.15 over those taking at least 100 ms either way;
- 7,040 go on to the second round, and take 7,936 s against 7,430 s; per pair, the geometric
  mean and the median are both 1.30 over those taking at least 100 ms. Most of the worst are
  images pairs;
- the remaining 3,831 conclude before the search starts, either way;
- in all, 8,014 s against 7,677 s.

The 260 that conclude with solutions went on to the second round when the first round gave up at
its first solution, and took 18 s in all then, against 6 s now. Of the pairs that go on to the
second round either way, 6,352 of 7,052 search the same number of nodes as they did then, and
the rest a few more, since the first round goes further before it gives up: a geometric mean of
1.007 over those with at least 10⁴ nodes.

The second round starts from the same root as an unstaged search: staging used to leave the
vertices that its first round fixed at the root unpropagated over the supplemental graphs, which
cost splitting a lot (si4_b06m_m800.09 went from 1.5 s to a timeout), and now refixes them.

## Restrictions and testing

It is refused, rather than silently disabled, in these cases:

- with induced mappings, less-constraints given by the user, threads, restarts or an enumerate callback;
- with local injectivity, because there are no proofs for it. Splitting would work: two
  vertices in different components could clash only if they have a common in-neighbour.
  Everything splitting does, though, is meant to be provable;
- when not counting;
- with S = 0, since every split has at least one possible footprint;
- with proof logging, unless there is a counting statement to prove.

See [option-compatibility.md](option-compatibility.md).

Restarts are refused because they would give wrong counts, and not only because they are
unproved. When counting, a restart's nogoods cut out solutions that have already been
counted, so unlike the staged first round's (see [Staging](#staging)), they have to be
enforced. A nogood with vertices in two components at a split cannot be: neither component's
search sees all of it, and combining by footprint does not know about it, so its solutions
are counted again. One inside a component that cites a decision above the split makes the
component's table depend on more than its cache key. And a restart from inside a
component's search would leave a partial table that has been counted nowhere. With the
refusal taken out, and restarts made only outside component searches, the path on 5 vertices
4–0–1–2–3 into the 7-vertex target with edges 1-2 0-3 1-3 1-4 3-4 0-5 1-5 3-5 1-6 2-6 3-6,
which has 126 solutions, is counted as 128 (`--variable-ordering domwdeg --value-ordering
degree --restarts luby --luby-constant 1 --split-components 20`), and about one in ten of
6,000 small random instances is overcounted, with or without the caches. It could be made
sound by splitting only where every nogood already has a false literal, or by joining
components that share a nogood and adding what is left of each nogood to the cache keys.
Neither is done.

`random_homomorphism_test.cc` checks it against the brute-force oracle on the oracle's
instances. It also checks it against plain counting on 1,600 sparser instances:

- with up to 8 pattern vertices;
- in all sixteen families, both injective and non-injective;
- with S from 1 (split only where the clash set is empty) to unlimited;
- with caches that are emptied at every insertion.

Sixteen hand-made mutations of the splitting code are all caught by the second of these
checks. Each gives a wrong count, except one, which crashes. The mutations are:

- ignoring clashes in the combining, or the −1 exception to them;
- making every image −1, or leaving out of the clash set the images a partner could share;
- keeping only one end of each clashing pair in the footprints;
- dropping an image before the last component that could clash with it, or ignoring the
  enclosing table's need for it;
- leaving the assigned vertices or the enclosing clash set out of a nested result;
- following only out-edges when finding components;
- ordering by component number rather than by search position;
- swapping where a combined key comes from;
- leaving the domains or the clash set out of either cache key.

The weakest of these is leaving the enclosing clash set out of the split cache's key, which
only two of the test's checks catch.

## Proofs

With a statement, the proof does not log solutions. Instead, the search builds the statement
as it goes (`gss/innards/split_proof.cc`), and derives that every solution lies in its root.
Then a tail turns the core into exactly the statement's tagged formula, which
`count_statement --opb` writes, and the proof ends `OUTPUT EQUIENUMERABLE`:

```shell session
$ ./build/glasgow_subgraph_solver --count-solutions --no-clique-detection --split-components 1000000 \
    --split-statement s.stmt --prove p --format lad pattern target
$ ./build/count_statement s.stmt --opb tagged.opb
$ veripb --force-checked-deletion p.opb p.pbp tagged.opb
```

The count is `count_statement`'s, with no further conditions.

### The statement

The statement mirrors the search.

- **Search nodes.** A search node's node is the `or`, over its children, of the `and` of a
  cube for what the child's decision assigned (the decision and its propagation) with the
  child's node. A solution is just its cube. With a table, a node has one such `or` per
  footprint.
- **Components under assumptions.** A split's component searches are proved under an
  assumption of their own: a fresh literal `sa<k>`, defined to mean that none of the values
  outside the component's domains are taken, in place of the decisions above the split.
  So a component's result is a level-0 fact, `~sa<k>` or one of its entries' nodes, and a
  cached result can be used again wherever the domains are the same. The split itself has
  such an assumption for all its vertices, which implies each component's by unit
  propagation.
- **Combining.** Combining two tables makes, for each new entry, the `or` of the `and`s of
  its pairs. The proof then derives, for each left entry, that under the split's assumption
  it goes into one of its new entries: each compatible right entry by the pair's definition,
  and each clashing one by injectivity.

  That last step needs to know where both entries put the vertices they clash on. When
  either entry is a cube or an `and` of cubes, unit propagation sees it. When both are
  `or`s, it cannot, so each entry's node gets a *footprint lemma* `~g ∨ y_v_t` for each
  image in its footprint, derived when the entry is made. Only the two fixed instances in
  `test-instances/split` need these. They were found by searching 2,000 random instances for
  a clash between two `or`s.
- **Free sets.** In the last combining step, each pair's node is the `and` of the two
  entries' nodes and a `distinct` node per kept free set, for its vertices and the values
  the pair leaves them. Its gate is the
  `and` of sub-gates of the proof's own: each vertex is at one of the values, and at most
  one of the vertices is at each value. The second kind are facts, from injectivity by one
  cutting planes step each. The first follow, for each pair, by unit propagation from the
  split's assumption, the entries' footprint lemmas and injectivity, and then that the pair
  leads to its new entry. A pair whose free set has fewer values than vertices is refuted by
  pigeonhole, as one cutting planes step adding up each vertex's "at one of the values" and
  each value's at-most-one. With these, each left entry goes into its new entries by unit
  propagation, as before.
- **Regrouping.** A split's result, regrouped by footprint over the enclosing table, goes back
  to the search node as that node's entries.
- **Hints.** The combining steps are hinted RUPs. Unhinted, each propagates the assumption
  and the entries' gates through every gate definition and nogood written so far, and on some
  instances that was most of VeriPB's time. The hints are:
  - the split's assumption's row and, for a table, the component's assumption's row and the
    table's line;
  - the entries' footprint lemmas, the copies `y -> x`, and injectivity;
  - the rows of the `or`s from a new entry's node down to a pair's node, and the pair's `and`;
  - a `distinct` node's row, its at-most-one facts, and the pair's "at one of the values"
    lemmas;
  - for a left entry going into its new entries, each right entry's pair, or its clash.

  VeriPB propagates over the hints alone, so a missing one fails the check. Where a line that
  a step needs cannot be found, such as a footprint lemma, the step is left unhinted instead
  (an empty `SplitProof::Hints`). The table's own line and the search's steps stay
  unhinted, since their reasons are whatever the search propagated.

Every `or` the search writes has its children told apart by one pattern vertex, which the
proof relies on (`SplitProof::disjunction`):

- A search node's `or` uses the branching vertex, which each child puts at its own value.
- Combining and regrouping `or`s are built as tries over the footprints, splitting at the
  first position where they differ.

  A −1 there means "at none of the members of the clash set that another child has", and at
  most one child of a trie node has it.

### Sharing nodes

The same node can come up many times: the same assignments below different decisions, or the
combining of two tables from the caches done over again. So a node is only written the first
time (`shared_node` in `split_proof.cc`), and after that it gets another parent. A node is looked
up by its kind and contents: a cube's assignment, or the children. Since children are
themselves shared, this finds equal subtrees from the bottom up. The ending also needs the vertex
that tells an `or`'s children apart, and their values there, but those are facts about the children,
so the ones from the first time are as good as any.

This is sound because a gate's definition depends on nothing else: a second gate would have the same
definition as the first. Nor can one node be two children of the same parent. An `and`'s children
have disjoint scopes, and an `or`'s differ on a vertex. A footprint lemma is also derived only once
for each node. What an abandoned split wrote is forgotten with it, so a later node cannot turn out
to be one that has been taken back.

The table is emptied when it reaches `split_cache_limit` bytes, after which nodes can be repeated.
Without a proof, the statement goes to its file as it is written, and this table is what keeps its
contents in memory.

Sharing makes the statement smaller, and everything in the proof that is per node. It does not make
the search smaller, or the part of the proof that follows the search.

### Taking back an abandoned split

Everything an abandoned split has written is sound: what it derived at level 0 is about gates it
defined, or under an assumption it defined. But the gates would stay in the core, where every later
propagation goes through them, and the nodes would be in the tagged formula. So both are taken
back, in the one pass (`SplitProof::start_tentative`, `keep_tentative` and `take_back_tentative`):

- The search's own levels are wiped, from the split's node down.
- While any split that could be abandoned is under way, each line at level 0, gate, sub-gate and
  node also goes on a log with how to remove it. Going back along the log removes lemmas before the
  gates they mention, and gates before their children's. A gate goes as in the proof's ending, by
  deleting each half of its definition with a witness. This is checked, and is possible here because
  no gate is in the preserved set until the ending. Its name is then used again.
- The statement's text is held back from its file meanwhile, and its end is cut off.

Attempts nest, and each is a position in the log. The results cached inside an abandoned split are
made of its nodes, so they are evicted, whether or not there is a statement, so that asking for
one does not change the search.

### The proof's ending

Every node's gate `g<i>` is defined into the core, both ways, when the node is written.
VeriPB checks a definition's `red` against the derived constraints too, so the downward rows
cannot be added later, once the search has derived things about the gate. The gates belong
to the proof: the tagged formula does not mention them.

At the end, the proof does the following:

1. **Back to the input.** It derives the root, and deletes the adjacency and injectivity
   constraints as implied by it. First, for each pattern vertex, it derives that the vertex is
   at none of the values that no solution gives it: one RUP from the root says that it is at
   one of the others, and one cutting planes step with the at-most-one over `y` does the rest.
   On a large sparse target that is most of the values, and it makes every adjacency row
   headed by one, and every injectivity pair with one, immediate. The other adjacency rows
   each follow from the root. Injectivity goes a pair at a time, for the vertices that
   some solution puts at that value, then summed into the at-most-ones. Both of these are
   hinted RUPs (`RowRefuter`): for an `or` with many children, and a pattern vertex and value,
   a lemma says which of the children can put the vertex there, and the hints for a row then
   only go through those. Each lemma is derived when a row first reaches its `or` for that
   vertex and value, because deriving them all can be far more than the rows ever use: on
   gen-s3-LV-g105, whose statement has 3 × 10⁷ nodes, that was over 10⁸ lemmas, and past 27 GB
   of proof and 60 GB of memory before the third of its nine vertices. The rows are taken a
   pattern vertex at a time, so that the analysis of which values each node can give a vertex,
   which writes nothing, is held for one vertex at once; the lemmas themselves, and their hints,
   are kept until they are deleted at the end. A row that would need too many hints is left to
   an unhinted RUP. It then swaps the `x` variables for the statement's `y` in the preserved
   set.
2. **Activity and tags.** It defines activity and tags from the gates, top down, and adds
   them to the preserved set:
   - the root is active when its gate holds;
   - any other node is active when one of its selectors is;
   - a tag holds when its `or` is active and its child's gate holds.
3. **Lemmas.** It derives these:
   - an active node's gate holds;
   - an active cube's literals hold;
   - for each `or`, what each child does to the vertex that tells the children apart.

   The vertex lemmas are built per node, bottom up, one small RUP each: from a cube's own
   row, from one child of an `and`, or from every child of an `or`.
4. **The tagged formula's rows.** It derives the tagged formula's own rows, among them each
   `or`'s at-most-one tag. That is one cutting-planes step over the children's vertex
   lemmas and the at-most-one on the vertex, weakened to the children's values, and another if
   one child is at none of the others' values. No row lists the values that no child is at, so
   the size of this does not depend on the target's.
5. **Deletions.** It deletes everything else, each deletion checked with a one-line subproof
   that is a hinted RUP:
   - Deleting a tag's "active and child holds implies tag" row is where VeriPB checks that
     the `or`'s children are disjoint.
   - The activity variables and the gates then leave the preserved set, and the gates'
     definitions go with witnesses.

Nearly every RUP in the ending is hinted, so few steps propagate over the whole database: the
exceptions are in step 1, one per pattern vertex for the unused values, the at-least-ones over
`x`, and the rows that would need too many hints. That matters most for deletions of the input's rows:
they are often the reasons for what VeriPB has propagated at the root, and after deleting a
reason, the next unhinted RUP rebuilds all of that from nothing. With the
deletions left to unhinted RUP, this part of the check takes 9.3 hours on si4_r001_m200.09,
against 81 s with hints.

With no solutions there is no statement, and the proof ends as an ordinary enumeration of
zero solutions. The statement file is then removed, and so it is on a timeout.

### Testing

`test-instances/split_proof_sweep.bash` (ctest `split_proof_sweep`) checks the count, the
statement's count and the proof on 150 small random instances, half of which split, and on
the two fixed ones.

Mutations that leave out a child's cube or the footprint lemmas are caught. So is an `or`
given an extra child that overlaps another, while the search stays valid, so that the count
goes up. For 36 such mutants, VeriPB rejects every proof:

- at the disjointness check, when the copy claims its original's value;
- at the false vertex lemma, when it claims none of the others'.

### Cost

These are six si instances, with targets of 200 vertices, solved with proofs and checked
with `veripb --force-checked-deletion`. Every one verifies `OUTPUT EQUIENUMERABLE` with the
plain count:

| Instance | Count | Solve | Check | Proof |
|---|---:|---:|---:|---:|
| si4_r001_m200.06 | 6,434,208 | 3.7 s | 27 s | 115 MB |
| si6_r001_m200.06 | 21,504,000 | 6.6 s | 27 s | 190 MB |
| si4_r001_m200.04 | 283,557,120 | 3.1 s | 36 s | 103 MB |
| si4_r001_m200.02 | 15,454,800 | 3.9 s | 44 s | 123 MB |
| si6_r001_m200.01 | 70,447,104 | 6.2 s | 57 s | 197 MB |
| si4_r001_m200.09 | 153,135,360 | 4.0 s | 301 s | 131 MB |

Checking time follows the number of search nodes rather than the proof's size. Plain proofs
of instances like these can be as slow, where the supplemental graphs make each RUP step
expensive. On top of that, here a search step's unit propagation runs through every gate
definition written so far, so checking is quadratic in the size of the search. Deleting
injectivity needs a step per pair of pattern vertices that some solution puts at the same
target vertex. Free sets account
for much of what is left: a build without them writes a 1.0 GB proof for si4_r001_m200.09,
which takes 25 s to solve and two hours to check.

## Complexity

Each component is searched once per distinct subproblem, so the components' counts add
rather than multiply. The combining is bounded by S per split, so for a fixed S it is
polynomial. It is not FPT in the number of clashing pairs, as Ryan's inclusion–exclusion
recursion is, but that recursion could be applied to the footprints instead.

## Results

These are all 15,356 counting instances of the standard benchmark families plus generated
sparse patterns into LV targets (gen-s, gen-m), without proofs, at S = 10⁶, with a 100 s
timeout, 80 at a time on one machine. Plain counting is the solver without
`--split-components`, from a sweep on the same machine with a 1,000 s timeout, and counted
here as finished only within 100 s. The geometric mean is of split time over plain time, over the
instances both finish where either takes at least 100 ms.

| Family | Instances | Plain finishes | Split finishes | Gained | Lost | Geomean |
|---|---:|---:|---:|---:|---:|---:|
| si | 1,170 | 950 | 1,018 | 69 | 1 | 0.44 |
| gen-s | 427 | 144 | 190 | 46 | 0 | 0.22 |
| gen-m | 308 | 30 | 39 | 9 | 0 | 0.28 |
| LV | 3,831 | 3,189 | 3,191 | 4 | 2 | 0.97 |
| images | 6,302 | 6,302 | 6,302 | 0 | 0 | 1.01 |
| meshes | 3,018 | 2,902 | 2,902 | 0 | 0 | 1.01 |
| scalefree | 100 | 100 | 100 | 0 | 0 | 1.01 |
| phase | 200 | 0 | 0 | 0 | 0 | |
| all | 15,356 | 13,617 | 13,742 | 128 | 3 | 0.91 |

Every count agrees with plain counting, on every instance both finish. The
three lost instances all take over 98 s plainly. Of the 128 gained, 69 are not finished
plainly within 1,000 s either. The largest gains are on the very sparse si patterns:

- si4_r001_m200.04 goes from 74 s to 3 ms;
- si4_r001_m200.03 goes from 81 s to 13 ms;
- si4_r001_m200.09, the caching example above, goes from 41 s to 17 ms;
- g6-g59-normed goes from 83 s to 75 ms.

On the 245 instances that split at least once and take at least 1 s either way, the
geometric mean is 0.13. The worst of them is gen-s3-LV-g47, at 1.7×. On instances that
never split, the cost is that of asking, as in [When it splits](#when-it-splits).
