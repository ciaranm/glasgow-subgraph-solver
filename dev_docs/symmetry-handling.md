# Symmetry handling by refutation order

**Status: a plan. None of this is in the solver.** The ideas have been checked on small
instances by two standalone prototypes (see [Evidence](#evidence)), and nothing has been
measured inside the solver.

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

So this is the same pruning as full SBDS, but only needs the orbit of one vertex under a
pointwise stabiliser. The number of solutions is `|G|` times the number found.

Without injectivity the deletions are still sound, but the completeness argument fails.

With both kinds of symmetry, duplicates can survive: a pattern symmetry and a target symmetry
can each move a decision, and cancel out. Exact counts are still possible. Give each solution
found a weight, the product over its decisions of

```
|orbit of p under H| × |orbit of t under L| / |{ q in the orbit of p : f(q) in the orbit of t }|
```

with `p`, `t`, `H` and `L` as they were when that decision was made. The weights sum to the
number of solutions. At each node, this is double counting the pairs `(q, u)` of a solution
that lie in the two orbits. With only pattern symmetries the product is `|G|`, and with only
target symmetries it is the product of the orbit sizes. Weights need not be integers, so they
must be added exactly.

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

### What has to change in our proofs

- **Nogoods must not go in the core.** `Proof::incorrect_guess` moves each one there, and
  `Proof::back_up_to_top` copies them there at a restart. Dominance has to re-prove every core
  constraint under the witness, and a nogood's image does not follow. This is for deleting
  `solx` constraints, which a decision proof does not have, so nogoods can stay derived.
- **The core must be symmetric.** The OPB model should be, and supplemental graph constraints
  are derived. Neither has been checked against the real encoding.
- **Cubes that fail in propagation need their nogood written**, if an image of it is used.
- **The proof cannot be streamed.** The list goes at the start, and every witness mentions all
  the later cubes. To begin with, buffer the steps, and write the proof at the end.

### Limits

- **Counting needs something else.** Each `solx` puts a constraint in the core that is not
  symmetric, and excluding a solution because its image was counted is not implied.
- **Size.** Each witness lists every later cube, so the bookkeeping is quadratic in their number.
  For eight pigeons in seven holes, symmetry took the search from 8660 nodes to 64, but the
  proof from 790KB to 826KB, about 600KB of which is this bookkeeping.

### A VeriPB extension

If a cube could be **appended to a loaded order**, witnesses would not mention cubes that do not
exist yet, and the proof could be streamed. Nothing would have to be retracted. Appending only
splits the tie between assignments in no cube so far, so what was strictly smaller stays so.
The doubtful part is earlier `red` steps that may have relied on that tie. This is a sketch,
and needs a proof.

## Computing the groups

- Use [dejavu](https://github.com/markusa4/dejavu) for generators and a Schreier structure.
  This adds a dependency. Vertex labels, edge labels, loops and edge directions all have to be
  encoded, and the group must be computed on the original graphs.
- An orbit is only needed when a node takes a *second* branch.
- `H` depends on which vertices are decided, not on their values, so it can be cached by that set.
- Once `H` is trivial, it is trivial for the whole subtree.

These matter. On the experimental `clean-dejavu` branch, which recomputes a stabiliser chain as
it goes, counting a star with six leaves in a random 40 vertex target took 5.5s without
symmetry, 0.015s with a static order, and 0.20s with a dynamic one.

dejavu is randomised and can miss symmetries. That is harmless for deciding, and proofs check
each permutation used. It is **not** harmless for counting, where the group order and orbits have
to be exact, so counting needs a deterministic completion of the Schreier structure.

## Interactions

To be moved into [option-compatibility.md](option-compatibility.md) as each is implemented.

| With | Plan |
|---|---|
| less-than and occurs-less constraints | Refuse. They are not implied. |
| `--assume` | Not symmetric. Use only automorphisms that preserve the assumptions, or refuse at first. |
| non-injective, locally injective | Sound for deciding. Refuse for counting. |
| induced, directed, labelled | Fine if the group is right. Labels and proofs are refused together already. |
| restarts, staging, when deciding | Fine. Images of nogoods are optional extra pruning. |
| restarts, when counting | A class can be counted twice, unless every image of each nogood is posted. Refuse at first. |
| threads, when deciding | Should be fine, as shared nogoods are implied. Each thread needs its own group state. |
| `--split-components`, `--print-all-solutions`, sampling | Refuse. These need every solution. |

## Plan

Start with deciding, injective, pattern symmetries, sequential.

1. **Groups.** Add dejavu, and a component that gives the orbit of a vertex under the stabiliser
   of a set, with a permutation for each member. Test it against brute force, including labels,
   loops and directed edges.
2. **Search.** Apply the rule in `HomomorphismSearcher::restarting_search`, after a value is
   refuted, both by propagation and by search. Domains are `const` there, and values are
   collected before the loop, so deletions need a local copy. Put deleting and skipping behind a
   hidden option.
3. **Testing.** Add the options to `option_sweep_test.cc` and `random_homomorphism_test.cc`. Most
   small random graphs have little symmetry, so add families that do.
4. **Measuring.** Compare with no symmetry on the usual benchmarks, for time and nodes. Look for
   the worst slowdowns, not the average. **This decides whether the rest is worth doing.**
5. **Proofs.** Buffered, as above, with nogoods kept derived. Extend the proof sweep.
6. **On by default** for deciding, if 4 and 5 allow it.
7. **Later**, in no fixed order: counting with pattern symmetries, target symmetries, both with
   weights, images of nogoods at restarts, and the VeriPB extension.

## Open questions

- Is deleting or skipping better, with dom/wdeg and value saving?
- Which images of nogoods are worth posting at a restart? There can be very many.
- How can counts be certified? Perhaps through
  [counting statements](counting-statements.md), which already show two formulas have equally
  many solutions.
- How much of this is new? Compare carefully with SBDS (Backofen and Will; Gent and Smith),
  GE-trees (Roney-Dougal et al.), and Puget's work on all-different problems and on dynamic lex
  constraints. The pruning is SBDS. What may be new is how little it needs here, the weights,
  and the order for proofs.

## Evidence

The prototypes are in [`symmetry-prototypes/`](symmetry-prototypes/). Both use undirected,
unlabelled, loopless graphs, with patterns of 3 to 5 vertices and targets of 4 to 7, induced and
not. They list the groups explicitly, and choose branches at random.

```shell
cd dev_docs/symmetry-prototypes
python3 search_prototype.py   # about 40 seconds
python3 proof_prototype.py    # about 30 seconds, needs veripb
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
