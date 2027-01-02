# Symmetry handling by refutation order

**Status: partly a plan. Deciding with pattern symmetries, target symmetries, or both is in the
solver, with proofs, behind the hidden `--pattern-symmetries` and `--target-symmetries` options (steps
1 to 4 of the [plan](#plan), and target symmetries from step 8). Pattern symmetries have been measured
on the usual benchmarks, and target symmetries only on a small sample (see
[Measurements](#measurements)). Counting with them is too, by [weights](#counting-by-weights), but only
by plain enumeration, and without proofs. Separately, [ordering](#counting-by-ordering-the-pattern)
counts with the pattern's symmetries by adding constraints before the search, and that goes with
splitting into components, and has proofs.** The ideas were first
checked on small instances by three standalone prototypes (see [Evidence](#evidence)).

The aim is symmetry handling that is safe enough to be on by default, and that can be proof
logged. The rule is: once `p = t` has been refuted at a node, delete its symmetric images from
the rest of that node. No order on solutions is chosen in advance. Whatever the search refutes
first is, by definition, smallest.

## Goals

1. **Safe with everything else.** Symmetry options and other options interact, and working out
   by hand which pairs are valid does not scale. We want one argument that covers them.
2. **Never much worse than no symmetry handling.** Static symmetry breaking can be
   exponentially worse on real instances. We want at most the cost of the group computations.
3. **Exact solution counts.**
4. **VeriPB proofs.**
5. **On by default**, eventually, at least for deciding injective instances.

Comparing many symmetry breaking methods is not a goal here. This is one method.

How far each goal is met by the argument alone:

- Goal 1 is met for deciding, where every deletion is implied. When counting, the deletions are
  symmetry breaking again, and each combination has to be argued or refused.
- Goal 2 can be proved only for heuristics without memory (see [Never worse](#never-worse)). With
  the defaults it has to be measured.

**The first question is whether "safe to turn on by default" is achievable for deciding.** Proofs
are part of answering it: they are how we know that a good result is not from cheating. So
proofs come before measuring, and a proof that is large, and written at the end, is acceptable
for now (see [Limits](#limits)).

## The problem with lex constraints

The usual approach adds constraints that allow only the lexicographically smallest member of
each class of equivalent solutions, for an order fixed beforehand. This has two costs:

- It fights the heuristics, which may prefer a part of the search the constraints exclude.
- The search can be about to reach a solution that is rejected for being the wrong member of
  its class. When deciding satisfiability, that is a solution thrown away.

Both come from fixing the order first. Finding the smallest solution *for a given order* can be
hard. Finding a solution *and an order for which it is smallest* is no harder than finding a
solution, because the order can be defined by what was found.

For a single solution that is trivial. For unsatisfiability or counting, the difficulty moves
to asking whether something is symmetric to what has been visited already, and in general that
is hard too. For pattern symmetries of an injective problem it is easy, as shown below.

## The rule

Let `G` be the automorphism group of the pattern, and `K` that of the target. At a node, let
`A` be the set of decisions, `H` the elements of `G` fixing every pattern vertex decided in
`A`, and `L` the elements of `K` fixing every target vertex used in `A`. Suppose the node
branches on `p`, and the subtree for `p = t` has been finished. Then, for the rest of the node:

| Symmetries | Delete |
|---|---|
| pattern | `t` from every vertex in the orbit of `p` under `H` |
| target | every value in the orbit of `t` under `L`, from `p` |
| both | every value in the orbit of `t` under `L`, from every vertex in the orbit of `p` under `H` |

The first branch at a node is never restricted. For the pattern this is `f(p) < f(q)` for each
other `q` in the orbit, where `<` is the order in which this node happens to try values.

`A` is the *decisions*, not everything assigned. Including propagated assignments is sound, but
makes `H` smaller and so can lose deletions.

### Deciding: every deletion is implied

Suppose `A ∧ p = t` has no solutions, and `h` in `H` takes `p` to `q`. A solution of
`A ∧ q = t` composed with `h` would be a solution of `A ∧ p = t`, so there are none. The
deletion follows from the problem alone, and by induction so does every refutation that uses
it. The argument for the target, and for both, is the same.

This is what meets the first goal:

- No solution is ever hidden.
- Anything else that is implied can be combined with it: the filters, supplemental graphs,
  all-different, and restarts.
- Nogoods stay valid for the original problem, so their images under *any* symmetry are valid
  too. That is not so with lex constraints, where a subtree can be empty only because its
  solutions were rejected, and its image need not be.
- Missing some symmetries is harmless. Any genuine automorphism gives a valid deletion.

What it cannot be combined with is anything that is *not* implied, such as
`--pattern-less-than`, or that is not symmetric, such as `--assume` (see
[Interactions](#interactions)).

### Counting: exactly one from each class

For an injective problem and pattern symmetries only, the rule is complete. Take two equivalent
solutions `f` and `f ∘ g`, and the node where the search separates them, with `f` in the branch
tried first, `p = t`. Both agree with `A`, so `f(g(a)) = f(a)` for each decided `a`, and
injectivity gives `g(a) = a`. So `g` is in `H`, and so is its inverse. Since `f ∘ g` takes
`g⁻¹(p)` to `t`, and `g⁻¹(p)` is in the orbit of `p`, the deletion removed it.

That shows at most one of each class is found. At least one is, too. Suppose a class lost every
member, and take the member `f` that was deleted earliest, at a node with decisions `A`, after
`p = t` was finished, by some `h` in `H`. Then `f ∘ h` agrees with `A` and takes `p` to `t`, so it
was in the subtree that had just finished. It was not found, so it was deleted before `f` was.

So this is the same pruning as full SBDS, but only needs the orbit of one vertex under a
pointwise stabiliser. The number of solutions is `|G|` times the number found.

Without injectivity the deletions are still sound, but the completeness argument fails. The
weights below are the answer: their derivation does not use injectivity.

#### A smaller group

The group used need not be all of `G`. A subgroup is a symmetry group too, and acts freely on
the solutions of an injective problem. So if generators are missed, the count is still exact,
provided that it is **the order of the group actually used** times the number found. Multiplying
by the order of the full group is wrong.

What is not safe is a group structure that disagrees with itself:

- an orbit taken over only some of the elements of a stabiliser;
- stabilisers that are each a genuine subgroup, but where a child's is not inside its
  parent's.

Both give wrong counts (see [Evidence](#evidence)). The robust form is to give each solution
found the product of the orbit sizes used at its decisions, and add those up. This is exact
whenever each node uses a genuine subgroup of its parent's group that fixes the parent's
branching vertex. It needs no group order, and with exact stabilisers it is the order of the
group.

For deciding, none of this matters. Any set of genuine automorphisms that fix the decided
vertices gives valid deletions.

#### Counting by weights

With both kinds of symmetry, duplicates can survive: a pattern symmetry and a target symmetry
can each move a decision, and cancel out. Exact counts are still possible. Give each solution
found a weight, the product over its decisions of

```
|orbit of p under H| × |orbit of t under L| / |{ q in the orbit of p : f(q) in the orbit of t }|
```

with `p`, `t`, `H` and `L` as they were when that decision was made. The weights sum to the
number of solutions, for any kind of injectivity, induced or not.

The argument is for one node. Let `S` be the solutions that agree with `A` and that no deletion at a
node above removed. `S` is closed under `H` and `L`: what was deleted above was all of one orbit from all
of another, under groups that contain these. Let `O` be the orbit of `p`, and `T1, T2, …` the orbits of
the values, in the order the node finishes with them. Put each `f` in `S` in the class of the first `Ti`
that `f` sends any of `O` to. The solutions found below `p = t`, for `t` in `Ti`, are those of class `i`
with `f(p) = t`. Now count the triples `(f, q, u)` with `f` in class `i`, `q` in `O`, `u` in `Ti` and
`f(q) = u`, giving each the weight one over the number of triples that `f` is in. The total is the size of
the class. The two groups take any `(q, u)` to any other, and keep the class and the weights, so each of
the `|O| × |Ti|` pairs has the same share, and the one that the search looks at is `(p, t)`. The divisor
of `f` is also the same for its images under the smaller groups below this node, so this can be repeated
there, and the weights multiply.

It needs the groups below a node to be subgroups of the ones at it, which is why `Stabilisers::Exact` is
not used when counting. Its groups are built at random, and kept by what is fixed and not by how the
search got there, so if one was incomplete, they might not nest. `CertainlyExact` completes the group
first, by checking every Schreier generator. The generators that fix what is decided always nest.

With only pattern symmetries the product is `|G|`, and with only
target symmetries it is the product of the orbit sizes. Weights need not be integers, so they
must be added exactly.

There is no shorter way to say how many solutions the deletions removed. The two groups together
do not act freely, so classes differ in size, and the rule leaves duplicates as well. This only
matters for counting: when deciding, nothing is removed, because every deletion is implied.

**This is how the solver counts.** The sizes are multiplied on the way down, and the divisor is worked
out for each solution found, if it could be anything but one. Counts are added up for each divisor, and
only put together at the end. If a search that was complete then gives a total that is not whole,
something is wrong, and the solver throws.

The weights have costs. When there are divisors, every solution has to be reached one at a time, which
rules out the last vertex and splitting, and a fraction cannot go in a
[counting statement](counting-statements.md). With one kind of symmetry, and injectivity if it is the
pattern's, there are none, so that is where to start with splitting and with proofs.

Skipping cannot be used. Propagation can still reach what is only skipped, and it would be counted.

### Counting by ordering the pattern

`--pattern-symmetries order` is not refutation order at all. It is the usual static method, for
counting injective mappings, and it is here because it can be proved.

Choose a pattern vertex p that some automorphism moves, and let O be its orbit. In an injective
mapping the members of O have different images, so exactly one of them has the lowest. Require that to
be p: p < q for each other q in O. Then do the same again with only the automorphisms that fix p, and
so on until nothing is left (`orbits_in_stabiliser_chain`). Every solution is then one of as many as
the product of the sizes of the orbits, which is the number of automorphisms, and exactly one of those
has every chosen vertex lowest in its orbit. So the count is the number of solutions found, times that.

- The second round of constraints does not undo the first, because what is left fixes p and maps O
  to itself. This needs each round's automorphisms to be among the last round's. They are the levels
  of a single `PermutationGroup`, built with the chosen vertices as its base, where that is so
  even if it is not complete. So unlike counting by weights, this does not have to be certain that nothing is
  missing, and for a complete graph with 100 vertices that is most of 12 seconds.
- "Lowest" is by the target's own numbering. Nothing is assumed about the target.
- They are constraints like any others, so there is nothing to argue about the search: it can branch, restart,
  learn nogoods, be staged, or use threads as it likes, and the multiplying is at the end. They are
  propagated by the code for `--pattern-less-than`.
- **Splitting** has to know that they join components. `HomomorphismModel::pattern_related_row` is what
  both of its searches for components use. A pattern with many symmetries can therefore
  come apart later than it would without the constraints, and this can make the search larger than
  splitting alone. We do nothing to avoid that.
- Vertices with the most neighbours are chosen first. Choosing differently is not known to be
  better or worse in general.

### Never worse

There are two ways to apply a deletion:

- **Delete** it from the domains, and let it propagate. This prunes more, but changes domain
  sizes, and so which variable is branched on. As with any extra filtering, the tree can
  occasionally be larger.
- **Skip** it: leave the domain alone, and do not branch on that value. The tree is then a
  subtree of the one without symmetry, *if* each node's choices depend only on that node.

The guarantee for skipping does not survive heuristics with memory. That means dom/wdeg, value
saving, restarts, and random value orders drawn from one shared stream. Dom/wdeg and value
saving are defaults when deciding, so there the claim has to be tested rather than proved.

## Proofs

For decision problems, the deletions can be justified with VeriPB's dominance rule. It works in
VeriPB 3.0.2 as it is.

### The order

List the refuted cubes `c1, c2, …` in the order they were refuted, where a cube is the decisions
and the failed assignment, `A ∧ p = t`. The **rank** of an assignment is the first cube in the
list that contains it, or last if none does. Comparing ranks is a preorder.

Suppose `f` is in the image of `ci` under some symmetry. Undoing the symmetry gives `f'` in
`ci`, of rank at most `i`. But `c1` to `ci` have all been refuted, so `f` is in none of them, and
its rank is greater than `i`. So `f'` is strictly smaller, and dominance excludes `f`.

An earlier version of this was a nested order following the search tree: "if A=1 and B=2 then
lex(C, D, E), else if A=1 and B=3 then …". That is a valid preorder too, if earlier cases count
as smaller than later ones, but the list is simpler. It says nothing about stabilisers, trees or
lex, so it covers pattern and target symmetries, images of old nogoods under any symmetry, and
restarts, which just carry on the list. Only cubes whose images are used need to be in it.

### The encoding

1. Before loading the order, introduce `di` and `si` for each cube by `red`, with witness 0, and
   move these to the core:
   - `di → x`, for each literal `x` of `ci`
   - `si → s(i-1) ∨ di`

   Only these directions are needed. `si` says that the assignment is in one of `c1` to `ci`.
2. Define the order over the `s` variables, as `si(right) → si(left)` for each `i`.
   Transitivity is one `rup` for each `i`. Load it.
3. When `ci` is refuted, `rup` its nogood, and then `¬di` and `¬si`. Keep those two for the rest
   of the proof, at level 0.
4. For each deletion, use `dom`. The witness is the symmetry on the `x` variables, with
   `di → 1`, `dj → 0` for `j > i`, and `sj → 1` for `j ≥ i`. No subproofs are needed.

The witness means that a permutation is needed, not just an orbit.

The `d` definitions have to be in the core, and that is why each witness sets the `d` of every
cube not yet refuted to 0. Leaving them derived would make the witnesses short, and would be
unsound: a witness of `di → 1`, `si → 1` and nothing else would then derive anything at all.
VeriPB does not allow it. `load_order` appears to move every derived constraint into the core, so
a definition left derived is checked as if it were there. (A proof of a satisfiable formula that
tries this is rejected, at the goal for the `d` definition.)

### What had to change in our proofs

All of this is done, in `Proof` and `innards/refutation_order.hh`.

- **Nogoods must not go in the core.** `Proof::incorrect_guess` moves each one there, and
  `Proof::back_up_to_top` copies them there at a restart. Dominance has to re-prove every core
  constraint under the witness, and a nogood's image does not follow. This is for deleting
  `solx` constraints, which a decision proof does not have, so nogoods can stay derived.

  These two and `solx` are the only moves to the core outside the split proofs, and restart
  nogoods are derived already. So a decision proof just leaves the move out, and this should not
  limit which features can be combined when deciding.

  Posting every image of each nogood does not lift the restriction, for two reasons:
  - The witness takes an assignment *into* the refuted cube, and the result has to satisfy the
    core. With that cube's nogood in the core, it cannot, whatever else is there.
  - Later witnesses come from other stabilisers, so the nogoods in the core would have to be
    closed under the whole group, and the orbit of one nogood can be as large as the group.
- **The order is loaded before anything else is derived**, because loading it moves what has been
  derived into the core.
- **The core must be symmetric.** The OPB model is, for every kind of injectivity, induced or not,
  directed or not, and with loops. Supplemental graph constraints are derived.
- **There can be no preserved set.** A witness must not mention preserved variables, and ours were
  all of the assignment variables. That set is for counting, so it is left out. `solx` needs one, so
  a solution is logged with `sol`.
- **Cubes that fail in propagation need their nogood written**, if an image of it is used. It was
  being written already.
- **The proof cannot be streamed.** The list goes at the start, and every witness mentions all
  the later cubes. So the steps are buffered in a file, and the proof is written at the end, with
  its constraints renumbered to come after the order.

A restart needs nothing special. Its nogoods are derived before what they depend on is wiped.

### Limits

- **Counting needs something else.** Each `solx` puts a constraint in the core that is not
  symmetric, and excluding a solution because its image was counted is not implied. See
  [Counting proofs](#counting-proofs).
- **Size.** Each witness lists every later cube, so the bookkeeping is quadratic in their number.
  No encoding that avoids this has been found for VeriPB as it is. For eight pigeons in seven
  holes, symmetry took the search from 8660 nodes to 64, but the proof from 790KB to 826KB, about
  600KB of which is this bookkeeping. The proof with symmetry was the larger one for four, five
  and six holes too.
- **The permutation.** Each witness also lists every `x` variable it moves: the pattern vertices
  moved, times the size of the target. The checker then looks again at every model constraint
  that mentions one. This is for each value deleted. On real instances it is most of the proof: with
  a target of 500 vertices or more, each deletion takes tens or hundreds of kilobytes.

Both are accepted for now. If the method turns out to be worth having, the extension below is
what makes the proofs small.

### Counting proofs, by ordering the pattern

`--pattern-symmetries order` with `--split-statement` is proved by changing variables before the search,
once for each orbit in the chain (`innards/pattern_order_proof.cc`). VeriPB, CakePB and the verified encoder
are used as they are, and none of them needs to know what an automorphism is.

For an orbit of p with k members q_0 = p, q_1, ..., and automorphisms h_i taking p to q_i, a mapping m
corresponds to the pair (i, m after h_i), where q_i is the member with the lowest image. The proof
introduces variables for the second, in the same form as the mapping, and k index variables, of which exactly one
is true, for the first. It derives the whole model again for the new mapping, and that p is
now lower than each other q. Then it takes the old variables out of the preserved set, as they
are a function of the new ones, and deletes the old constraints, each of which follows from the
new ones. What is left is a formula of the same form with the same number of solutions.

- **It is the derivation of the new model that checks the automorphism.** If h_i is not one, then some
  adjacency constraint does not map to another, and the proof has nothing to cite.
- The size is the sum of the orbits' sizes times the size of the model. What it saves in the search is up
  to their product.
- The constraint that p is lower than q is written as rows like those for adjacency, both ways: q at t needs p
  at something below t, and p at t needs q at something above. Everything that the propagator
  does then follows by unit propagation. They are in `model_adjacency_labels` with the real adjacency
  rows, so splitting proofs need nothing new.
- After this, `Proof` gives the new names and line numbers in place of the old ones
  (`change_assignment_variables`), so everything later is unaware of it.
- **The statement** has one more variable for each orbit, after the pattern's vertices, with the orbit's
  size as its domain. Its root is an `and` of what the search found, and a `distinct` node for each of these on its own,
  which is how the count is multiplied. The translation of a statement is unchanged.

### Counting proofs, by weights

A sketch, not worked out. It may be possible to do this as
[split counting](split-counting.md#proofs) does, with a counting statement in place of `solx`.

- With a statement, what the search derives for a finished subtree is "every solution in this
  cube is an object of this node". That is implied, so its images are implied too, as when
  deciding.
- The count then comes from the statement's shape: an `or` over the orbit, whose children are
  one shared child with its variables permuted. The counter needs no group theory, and the count
  is the product of orbit sizes from [A smaller group](#a-smaller-group).
- It needs a new kind of node, for a child with its variables permuted. `distinct` already does
  this for interchangeable vertices, but not for a group in general.
- The open part is deriving the image. The cube definitions would have to mention gates. A gate
  defined before the order is loaded ends up in the core, where the witness has to preserve it,
  and one defined afterwards cannot be added to a definition that the order already depends on.
  This probably needs the extension below.

### A VeriPB extension

If a cube could be **appended to a loaded order**, witnesses would not mention cubes that do not
exist yet, and the proof could be streamed. Nothing would have to be retracted. Appending only
splits the tie between assignments in no cube so far, so what was strictly smaller stays so.
The doubtful part is earlier `red` steps that may have relied on that tie.

Extending and shrinking an order as the proof goes is understood in theory, and is sound subject
to some messy technicalities (Ciaran). It is to be looked at carefully only once the method as a
whole has been shown to be worth it. CakePB would need it too.

## Computing the groups

- Use [dejavu](https://github.com/markusa4/dejavu) for generators. This adds a dependency.
  Vertex labels, edge labels, loops and edge directions all have to be encoded, and the group
  must be computed on the original graphs.
- Check each generator against the input graphs ourselves. Then nothing depends on dejavu being
  right, only on how much it finds.
- An orbit is only needed when a node takes a *second* branch.
- `H` depends on which vertices are decided, not on their values, so it can be cached by that set.
- Once `H` is trivial, it is trivial for the whole subtree.

These matter. On the experimental `clean-dejavu` branch, which recomputes a stabiliser chain as
it goes, counting a star with six leaves in a random 40 vertex target took 5.5s without
symmetry, 0.015s with a static order, and 0.20s with a dynamic one.

The exact stabiliser of an arbitrary set of decided vertices means changing the base of the
Schreier structure as the variable order changes. For deciding there is a nearly free
alternative, which is sound because any subgroup is: keep only the generators that fix every
decided vertex, and take the orbit under those. Measure it against the exact orbit.

**For targets, that alternative is the default**, and for patterns the exact stabiliser is. Of the
2,230 distinct targets in the usual benchmarks, 1,210 have a non-trivial automorphism. Many of those
have thousands of vertices and hundreds of generators, each moving only a few vertices. Building the
exact group took over a second for some, and did not finish in 15 s for 23 of them, and the solver's
timeout does not interrupt it. So the generators are stored by what they move, which makes an orbit
cheap enough not to be cached.

dejavu is randomised and can miss symmetries. That is harmless for deciding, and proofs check
each permutation used. It is harmless for counting as well, as long as the multiplier is for the
group that was used (see [A smaller group](#a-smaller-group)). What counting cannot have is a
Schreier structure that is incomplete for its own generators, which gives orbits that are too
small, or stabilisers that do not nest. How dejavu's structure behaves there has not been checked.
So for counting, the structure is completed deterministically.

A randomised group also makes the search tree differ between runs, unless it can be seeded.

## Interactions

To be moved into [option-compatibility.md](option-compatibility.md) as each is implemented.

| With | Plan |
|---|---|
| less-than and occurs-less constraints | Refuse. They are not implied. |
| `--assume` | Not symmetric. Use only automorphisms that preserve the assumptions, or refuse at first. |
| non-injective, locally injective | Fine, for deciding and for counting. |
| induced, directed, labelled | Fine if the group is right. Labels and proofs are refused together already. |
| restarts, staging, when deciding | Fine. Images of nogoods are optional extra pruning. |
| restarts and staging, when counting | A class can be counted twice, unless every image of each nogood is posted. Refused. |
| threads, when deciding | Should be fine, as shared nogoods are implied. Each thread needs its own group state. |
| `--split-components` | Refused, except for [ordering](#counting-by-ordering-the-pattern). |
| `--print-all-solutions`, `--solution-limit`, sampling | Refused. These need every solution. |
| threads, when counting | Refused. |

## Plan

Start with deciding, injective, pattern symmetries, sequential.

1. **Groups.** Add dejavu, and a component that gives the orbit of a vertex under the stabiliser
   of a set, with a permutation for each member. Test it against brute force, including labels,
   loops and directed edges. **Done**, in `innards/automorphisms.hh` and
   `innards/permutation_group.hh`. It has both the exact stabiliser and the one from the
   generators that fix every decided vertex. Only generators are taken from dejavu. The
   Schreier structure is our own, seeded, and built from random elements, and then completed
   deterministically when counting.
2. **Search.** Apply the rule in `HomomorphismSearcher::restarting_search`, after a value is
   refuted, both by propagation and by search. Domains are `const` there, and values are
   collected before the loop, so deletions need a local copy. Target symmetries also delete from the
   branching vertex itself, so a value has to be looked at again when its turn comes. Put deleting and skipping behind a
   hidden option. **Done**: `--pattern-symmetries delete` or `skip`, and `--pattern-stabilisers
   exact` or `generators`. It is not limited to injective, since the argument when deciding does
   not need that.
3. **Testing.** Add the options to `option_sweep_test.cc` and `random_homomorphism_test.cc`. Most
   small random graphs have little symmetry, so add families that do. **Done**. The patterns are
   made from a random permutation, so that they have it as an automorphism. One test checks that
   skipping never takes more nodes when the heuristics have no memory.
4. **Proofs.** Buffered, as above, with nogoods kept derived. Large proofs are fine at this
   stage. Check a dominance step against the real OPB model first. Extend the proof sweep. **Done**.
   `test-instances/symmetry_proof_sweep.bash` has hand-built instances that cannot be proved without
   the dominance steps, and random ones.
5. **Measuring.** **Done without proofs, and partly with** (see [Measurements](#measurements)). Compare with no symmetry on the usual benchmarks, for time and nodes. Look for
   the worst slowdowns, not the average. Check proofs for what is measured, as far as their size
   allows. **This decides whether the rest is worth doing.**
6. **On by default** for deciding, if 4 and 5 allow it.
7. **Then**, if it is worth it, the VeriPB extension, so that proofs are small and can be
   streamed.
8. **Later**, in no fixed order: counting and its proofs, target symmetries, and images of nogoods
   at restarts. **Counting is done** for plain enumeration, without proofs. **Target symmetries, and both
   together, are done for deciding**, as `--target-symmetries` and `--target-stabilisers`. If both are
   used, they have to either both delete or both skip.

## Measurements

**Search**, on the 14,621 standard instances, deciding, with a 1000 s limit and the default options
(January 2027). Of these, 8,098 have a pattern with a non-trivial automorphism.

| On those 8,098 | Solved | Total time | Runtime, where at least 100 ms | Nodes |
|---|---|---|---|---|
| no symmetry | 8,001 | | | |
| delete, exact | 8,009 (+9, -1) | -7.7% | 0.84 | 0.53 |
| delete, generators | 8,007 (+7, -1) | -5.7% | 0.87 | 0.60 |
| skip, exact | 8,007 (+7, -1) | -5.0% | 0.96 | 0.86 |
| skip, generators | 8,003 (+3, -1) | -2.7% | 0.98 | 0.89 |

The gain is in refuting: 0.75 on unsatisfiable instances, and 1.04 on satisfiable ones. The worst
slowdowns are all satisfiable, and with other heuristic seeds are no worse than without symmetry.
On the other 6,523 instances, the search is the same, and looking for automorphisms takes 0.24 ms at
the median and 23 ms at most.

**Target symmetries** have only had a quick look: 475 instances with a symmetric target that are not
instant (up to 100 from each family), a 10 s limit, and one run each, so small differences mean
nothing. Times and nodes are geometric means over what both solved.

| | Solved | Unsatisfiable: time, nodes | Satisfiable: time, nodes |
|---|---|---|---|
| pattern, exact | +6, -3 | 0.92, 0.85 | 0.92, 0.82 |
| target, generators | +11, -2 | 1.05, 0.82 | 1.04, 0.95 |
| both | +18, -2 | 0.97, 0.69 | 1.04, 0.85 |
| target, exact | +10, -22 | 1.30, 0.78 | 1.18, 0.91 |

The gain is nearly all in `largerGraphs`, where target symmetries take refuting to 0.45 of the nodes, and
much of that is from a few targets. Elsewhere, looking for the target's automorphisms can cost more than
it saves: it takes 5 ms at the median and 0.7 s at most, on instances that are often solved in less. For
exact stabilisers, one instance was still running after 60 s, which is the group being built.

**Counting** has been compared with every other count known for the 1,802 benchmark instances known to
have solutions, from this solver with and without splitting, and nine others, with a 10 s limit. Of the
1,489 that finished in some way, 1,487 had been counted by one of the others. All 5,582 counts that
finished were right: with pattern symmetries, target symmetries, both, and both with the other kinds of
stabilisers.

| Finished in 10 s | |
|---|---|
| plain enumeration | 1,223 |
| with target symmetries | 1,287 |
| with pattern symmetries | 1,438 |
| with both | 1,489 |
| splitting, without symmetries | 1,430 |

With both, there are 0.055 times the nodes where plain enumeration finishes too, and nothing it finishes
is lost. Plain enumeration did not finish 105 of the 1,489 in 1000 s either. Small random instances of every
kind are compared with brute force in `random_homomorphism_test.cc`.

**Proofs**, on about 41,500 random proofs that excluded an image, over every kind of injectivity,
induced, directed, loops, filters, restarts and staging: all were verified but one, which is an induced
refutation of equal size on directed graphs, and fails without symmetries too (see
[proof-logging.md](proof-logging.md)). Of 2,068 dominance steps that `rup` could not replace, all were
rejected with the identity as the witness. On one proof, `cake_pb` agreed with VeriPB about the
identity for each of its 226 steps.

With target symmetries as well, of 18,529 more random proofs that excluded an image, 14,559 of them using
the target's or both, none was rejected, and nor was the 3.1 GB proof for a benchmark instance
(largerGraphs-g7-g74, with pattern symmetries), which took 27 minutes to check. Of 1,123 steps that
`rup` could not replace, all were rejected with the identity as the witness. Ignoring all but the first
decision for target orbits gave wrong answers in `random_homomorphism_test.cc`, and 17 failures in the
proof sweep.

Making the pattern's orbits ignore all but the first decision, which is unsound, left every hand-built answer
right, but 27 of the 720 proofs in the sweep were rejected.

Whether a proof is larger or smaller with symmetry depends on how much of the search goes away. For
disjoint edges, one more than fit:

| Edges | Nodes, without and with | Proof | Checking |
|---|---|---|---|
| 4 | 918, 12 | 620 KB, 318 KB | 0.07 s, 0.05 s |
| 5 | 14,827, 40 | 12 MB, 2.1 MB | 1.3 s, 0.3 s |
| 6 | 363,492, 37 | 341 MB, 6.2 MB | 45 s, 0.8 s |

On benchmark instances they are usually several times larger, and beyond a few thousand search nodes
are not practical.

**Proofs for ordering.** On 51,500 random instances (directed or not, with loops or not, connected or not, with
every kind of split, abandoned splits and staging), every count was right, and VeriPB accepted every proof. On benchmark instances
where splitting alone has large proofs they can be far quicker to check: 10 s for LV-g2-g18, which took 3,834 s without. For LV-g4-g15, one
solution is found, which counts for 3,628,800. `cake_pb_iso` verified the counts for the four
small instances tried.

## Open questions

- Which images of nogoods are worth posting at a restart? There can be very many.
- How can counts be certified? By [ordering](#counting-proofs-by-ordering-the-pattern), for the pattern. For
  weights, perhaps as in [this sketch](#counting-proofs-by-weights).
- How much of this is new? Compare carefully with SBDS (Backofen and Will; Gent and Smith),
  GE-trees (Roney-Dougal et al.), and Puget's work on all-different problems and on dynamic lex
  constraints. The pruning is SBDS. What may be new is how little it needs here, the weights,
  and the order for proofs.

## Evidence

The prototypes are in [`symmetry-prototypes/`](symmetry-prototypes/). All use undirected,
unlabelled, loopless graphs, with patterns of 3 to 6 vertices and targets of 4 to 7, induced and
not. They list the groups explicitly, and choose branches at random.

```shell
cd dev_docs/symmetry-prototypes
python3 search_prototype.py     # about 40 seconds
python3 proof_prototype.py      # about 30 seconds, needs veripb
python3 subgroup_prototype.py   # about 40 seconds
```

**Search**, on 293,528 instances, compared with brute force. There were no wrong decisions, lost
classes, wrong counts, or invalid nogoods, for pattern, target or both. That includes deciding
with restarts and every image of every nogood. For pattern symmetries, over the full search:

| | Nodes, compared with no symmetry | Instances with a larger tree |
|---|---|---|
| delete | 32% | 853 |
| skip | 43% | 0 |

With both kinds of symmetry, about 5% of instances had duplicates left.

**Proofs**, on about 164,000 proofs of unsatisfiable instances, with and without restarts. All
were verified. This is weaker than it sounds, because on most instances this small `rup` could
have replaced every `dom`. Of 2,671 proofs with a chosen step that did need dominance, all were
rejected with the identity as the witness, and all were rejected with nogoods in the core.

**Smaller groups**, on 637,871 instances with a pattern symmetry, counting with pattern
symmetries, compared with brute force, deleting and skipping:

| Group used | Count | Wrong, deleting | Wrong, skipping |
|---|---|---|---|
| a random subgroup, exact stabilisers in it | its order × found | 0 | 0 |
| the same | the full group's order × found | 169,656 | 169,656 |
| at each node, a random subgroup of the parent's | sum of products of orbit sizes | 0 | 0 |
| at each node, a random subgroup of the true stabiliser | the same | 6,034 | 5,422 |
| the true stabiliser, orbit over some of its elements | the same | 51,706 | 48,496 |

The subgroup was a proper one on 483,661 of the instances.
