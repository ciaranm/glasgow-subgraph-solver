#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_HOMOMORPHISM_PROOFS_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_HOMOMORPHISM_PROOFS_HH 1

#include <gss/formats/input_graph.hh>
#include <gss/homomorphism.hh>
#include <gss/innards/automorphisms.hh>
#include <gss/innards/processed_graphs_data.hh>
#include <gss/innards/proof.hh>

#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace gss::innards
{
    // The homomorphism adjacency-line proof state: for each (graph g, pattern p, pattern q,
    // target t) the adjacency constraint's label, its numeric line id (for deleting a
    // transiently-derived one), and its permitted target set (needed to cancel a self-loop
    // term). Keyed entirely by index, not name. Owned by the middle layer -- every derivation
    // that reads or writes it lives here now (the generic Proof no longer touches it).
    //
    // On a directed pattern a graph's rows are not symmetric, and a row (g, p, q, t) saying
    // "p maps to t implies q maps into T_g(t)" has a transposed counterpart, "q maps to t
    // implies p maps to some u with t in T_g(u)", keyed (transposed(g), q, p, t). The model
    // holds the original graph's (g = 0) transposed rows, the in-edge rows "p maps to t implies
    // its in-neighbour q maps to an in-neighbour of t" (and, induced, their non-edge
    // counterparts); the supplemental graphs' are derived like their forward rows.
    struct AdjacencyProofLines
    {
        static constexpr auto transposed(long g) -> long
        {
            return -1 - g;
        }
        static constexpr long in_edge_slot = -1; // transposed(0)

        // Not for any graph: these are for prove_pattern_order's constraints, "p maps to t implies
        // q maps to something below t", and the same with above.
        static constexpr long below_slot = 1l << 30, above_slot = below_slot + 1;

        std::map<std::tuple<long, long, long, long>, std::string> labels;
        std::map<std::tuple<long, long, long, long>, long> ids;
        std::map<std::tuple<long, long, long, long>, std::vector<long>> permitted;
    };

    // An adjacency row of the OPB model: "p maps to t implies q maps to one of the permitted
    // values", with the slot it is keyed under (0, in_edge_slot for an in-edge row, or for those that
    // prove_pattern_order adds, below_slot or above_slot).
    struct ModelAdjacencyRow
    {
        int p, t, q;
        long slot;
        std::string label;
    };

    // The "solver-proofs" middle layer for the homomorphism solver. It owns the mapping
    // from internal vertex indices to their proof names, and the homomorphism-specific
    // proof derivations, reading the ProcessedGraphsData directly rather than having the
    // solver core marshal it across a narrow boundary. It is the solver's interface to
    // proof logging (solver core -> HomomorphismProofs -> generic Proof writer).
    //
    // For now its derivations still call the generic Proof methods, which take pre-built
    // NamedVertex vectors -- so that marshalling lives here now. Leaning the Proof API so
    // these can walk the bitsets and emit directly (deleting the marshalling) is a later
    // step; see dev_docs/preprocessor-refactor.md.
    class HomomorphismProofs
    {
    private:
        std::shared_ptr<Proof> _proof;
        std::vector<std::string> _pattern_names, _target_names;

        // The adjacency-line cache, written and read by this layer's model emission and
        // supplemental / degree / NDS derivations. Formerly held by Proof and reached through
        // Proof::adjacency_proof_lines(); now owned here directly.
        AdjacencyProofLines _adjacency;

        // Local injectivity is a homomorphism-only encoding, so its constraint labels and
        // the flag saying we are using it live here rather than in Proof: nothing outside
        // this layer ever read them.
        bool _locally_injective = false;
        std::map<std::pair<int, int>, std::string> _locally_injective_constraints;

        // Whether the pattern is directed, so that the model has in-edge rows (keyed under
        // AdjacencyProofLines::in_edge_slot) and the exact-path graphs count directed walks.
        bool _directed = false;

        // Whether the model carries the global injectivity constraints, which the
        // loop-cancelled adjacency derivations rely on.
        bool _injective = false;
        // See model_adjacency_labels.
        std::vector<ModelAdjacencyRow> _model_adjacency_labels;

        // For prove_pattern_order's constraints, the values below and above each.
        std::vector<std::vector<long>> _values_below, _values_above;

        // For each pattern edge (p,q) whose supplemental adjacency constraint was emitted
        // under subsumption elision, the slot whose (strongest) constraint we kept. Used to
        // re-derive an elided weaker constraint on demand (see ensure_supplemental_adjacency).
        std::map<std::pair<int, int>, unsigned> _kept_supplemental_slot;
        // Supplemental adjacency lines created transiently for a degree/NDS check, to delete
        // once it is done.
        std::vector<std::tuple<int, int, int, int>> _pending_transient_adjacencies;

        // Lazy emission: the kept (post-subsumption) supplemental adjacency derivations are
        // registered here rather than emitted up front, and materialised on first use -- a
        // degree/NDS root read, an assignment of x_p_t, or a forward-check removal of t from
        // dom(p). A supplemental for antecedent (p,t) is needed only when x_p_t's value is
        // decided by adjacency during search, so a head never touched is never emitted.
        // pending_supplementals maps the constraint key (g,p,q,t) to its emit closure;
        // pending_by_antecedent indexes those keys by antecedent (p,t).
        std::map<std::tuple<long, long, long, long>, std::function<void()>> _pending_supplementals;
        std::map<std::pair<int, int>, std::vector<std::tuple<long, long, long, long>>> _pending_by_antecedent;

        // For each pattern->target assignment (p,t) already refuted, the proof line (or model
        // constraint) that eliminated it. The NDS pigeonhole cites these when summing up the
        // block of already-eliminated cells; need_elimination fills any that are still missing.
        std::map<std::pair<int, int>, long> _eliminations;

        // The exact degree and NDS rules (induced, equal sizes) run the forward pigeonholes on
        // the inverse mapping, which is itself an induced injective mapping when the sizes are
        // equal. What that needs, besides the model: surjectivity, every target vertex has a
        // preimage (_surjectivity_labels, by target vertex, derived when first wanted); reverse
        // adjacency rows, if p is at t and z is a neighbour of t then z's preimage is a
        // neighbour of p (_reverse_adjacency_labels, keyed (p, t, z)); and, for each
        // supplemental slot the reverse rows can be derived for, how
        // (_reverse_slots: the exact-path threshold, or 0 for distance 3).
        std::map<int, std::string> _surjectivity_labels;
        std::map<std::tuple<int, int, int>, std::string> _reverse_adjacency_labels;
        std::map<unsigned, unsigned> _reverse_slots;

        // State for the pattern-is-a-clique shortcut (see prepare_clique_shortcut): the "t is
        // used" variable names, the line saying a used t has some pattern vertex mapped to it,
        // and, per target vertex a once first needed, the k lines "p -> a means no
        // non-neighbour of a is used".
        std::vector<std::string> _clique_used_names;
        std::vector<long> _clique_used_implies_mapped;
        std::map<int, std::vector<long>> _clique_neighbourhood_lines;
        auto clique_shortcut_non_edge(const InputGraph & pattern, const InputGraph & target, int a, int b) -> std::string;

        // Ensure p->t is eliminated (as a scratch unit at the root level), for the NDS
        // pigeonhole to cite; a no-op if it already is.
        auto need_elimination(int p, int t) -> void;

        // For the inverse mapping, emitted at level 0 when first wanted (restore_level is the
        // level to return to afterwards). The reverse adjacency row needs z adjacent to t.
        auto surjectivity_label(int z, int restore_level) -> const std::string &;
        auto reverse_adjacency_label(const ProcessedGraphsData & graphs, unsigned max_graphs, int p, int t, int z,
            int restore_level) -> const std::string &;

        // The reverse supplemental row for slot g: if p is at t, then u's preimage is in
        // P_g(p) other than p, for u in T_g(t) other than t. For g = 0 it is the reverse
        // adjacency row; otherwise it is derived at the scratch level and its line returned.
        auto reverse_supplemental(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned g, int p, int t, int u,
            int scratch) -> std::string;

        // Register a supplemental derivation to be emitted lazily (no-op if already pending
        // or already emitted): key is (g,p,q,t), antecedent is (p,t).
        auto register_supplemental(const std::tuple<long, long, long, long> & key, int p, int t,
            std::function<void()> emit) -> void;
        // Run the pending derivation for one key (idempotent); true iff it emitted.
        auto materialise_one(const std::tuple<long, long, long, long> & key) -> bool;

        // Derive the exact-path (G^[gx2]) adjacency constraint for one head: "p maps to t
        // implies q maps to a vertex reachable from t by enough 2-walks". g is the slot the
        // constraint is recorded under; between_p_and_q are the (capped) common neighbours of
        // p and q; n_t / d_n_t are the neighbours of t in the original / exact-path graph; and
        // two_away_from_t pairs each vertex two hops from t with their common neighbours with
        // t. Emits through the generic Proof primitives over the shared adjacency cache.
        // Emit one original-graph (g=0) adjacency constraint into the OPB model: "p maps to t
        // implies q maps to one of the permitted target vertices", labelled @adj..., and record
        // it (with its permitted set) in the shared adjacency cache. The model-emission analogue
        // of Proof::create_adjacency_constraint, which is kept for the clique / common-subgraph
        // solvers; this is the homomorphism solver's own path.
        // With in_edge, it is the in-edge row of an arc q -> p (or, induced, of a non-arc),
        // labelled @inadj... and keyed under in_edge_slot.
        auto emit_adjacency_constraint(int p, int q, int t, const std::vector<int> & permitted, bool in_edge = false) -> void;

        // With transposed (directed patterns only), it is the transposed row: between_p_and_q
        // are then the middle vertices of walks p -> b -> q, and n_t, two_away_from_t and d_n_t
        // are about walks out of t.
        auto emit_exact_path_graph(int g, int p, int q, const std::vector<int> & between_p_and_q,
            int t, const std::vector<int> & n_t,
            const std::vector<std::pair<int, std::vector<int>>> & two_away_from_t,
            const std::vector<int> & d_n_t, bool transposed = false) -> void;

        // Derive a distance-3 (G^3) adjacency constraint for one head, by the route the pattern
        // takes from p to q: a direct edge (distance_1), a single intermediate vertex
        // (distance_2), or a two-vertex path. d1/d2/d3_from_t are the target vertices within
        // distance 1/2/3 of t. Emits through the generic Proof primitives. With transposed
        // (directed patterns only), the route is followed backwards along its arcs, through
        // the in-edge rows, and the d's are the vertices from which t is that close.
        auto emit_distance3_graph_distance_1(int g, int p, int q, int t, const std::vector<int> & d3_from_t, bool transposed = false) -> void;
        auto emit_distance3_graph_distance_2(int g, int p, int q, int path1, int t,
            const std::vector<int> & d1_from_t, const std::vector<int> & d2_from_t,
            const std::vector<int> & d3_from_t, bool transposed = false) -> void;
        auto emit_distance3_graph(int g, int p, int q, int path1, int path2, int t,
            const std::vector<int> & d1_from_t, const std::vector<int> & d2_from_t,
            const std::vector<int> & d3_from_t, bool transposed = false) -> void;

        // Assert an extra-shape-graph adjacency constraint ("p maps to t implies q maps to one
        // of n_t in shape graph g"), recording its label in the shared adjacency cache.
        auto emit_shape_graph(int g, int p, int q, int t, const std::vector<int> & n_t) -> void;

    public:
        HomomorphismProofs(const std::shared_ptr<Proof> & proof, const InputGraph & pattern, const InputGraph & target);

        [[nodiscard]] auto pattern_vertex(int v) const -> NamedVertex;
        [[nodiscard]] auto target_vertex(int v) const -> NamedVertex;

        // Emit the OPB model: a set of variables per CP variable, the (local-)injectivity
        // constraints, the adjacency constraints (and, for induced, the non-adjacency
        // constraints), the preserved set, then finalise, and assert any assumptions. Operates on the raw input graphs
        // (it runs before the model is built), so it is the solver's first proof step.
        auto emit_model(const InputGraph & pattern, const InputGraph & target, const HomomorphismParams & params) -> void;

        // Go from the model to one over new assignment variables, where the vertex chosen for each
        // of these orbits is at a lower value than the rest of its orbit, and prove that
        // each of its solutions stands for as many solutions of the model as the product of the
        // orbits' sizes. Everything after this is about the new variables. The choice
        // of a member of the ith orbit is a variable of the counting statement's, after the
        // pattern vertices. This has to be the first thing in the proof.
        auto prove_pattern_order(const std::vector<OrbitInChain> & orbits) -> void;

        // Derive the loop-cancelled forms of the adjacency constraints (a PBP derivation the
        // degree / supplemental-graph / distance-3 pols rely on). Deferred out of emit_model
        // and run by the search step, after the cheap concluding steps have had their chance:
        // an early conclusion (pattern-too-big, target-loop, clique) then never pays for these
        // derivations, while an instance that reaches search emits a byte-identical proof.
        auto derive_loop_fixed_adjacencies() -> void;

        /// The values that a model adjacency row leaves to its q.
        [[nodiscard]] auto model_adjacency_permitted(const ModelAdjacencyRow & row) const -> const std::vector<long> &;

        // Each adjacency constraint emit_model wrote into the model, or what prove_pattern_order
        // put in place of it, and then that function's own constraints, which are of the same form.
        [[nodiscard]] auto model_adjacency_labels() const -> const std::vector<ModelAdjacencyRow> &;

        // Prove the supplemental graphs that have just been built into the
        // ProcessedGraphsData. max_graphs is the bitset stride; number_of_exact_path_graphs
        // / slot identify which graph(s) within the data the derivation is about.
        // exact_path_index_and_slot pairs each surviving exact-path graph's index (the
        // path-count threshold) with the slot it occupies; exact_path_1_slot is where the
        // "at least one 2-path" graph lives (needed to justify all of them). Decoupling
        // the index from the slot lets inert-graph elimination renumber the supplementals.
        //
        // The supplemental adjacency constraints nest: for a fixed (p,t,q), the target set
        // shrinks as the path-count threshold grows (exact-path-k+1 subset of exact-path-k,
        // both subset of distance3), and a smaller-set constraint with the same head
        // syntactically subsumes a larger-set one. So we only emit the strongest (set-minimal)
        // constraint per head: prove_exact_path_graphs emits, for each pattern edge (p,q),
        // just the highest exact-path index that holds, and returns the (p,q) pairs it covered
        // so prove_distance3_graphs can skip them (distance3 is always the weakest). The
        // weaker constraints a per-graph degree/NDS check needs are created-then-deleted there
        // (see proof.cc); search-RUP can always fall back to the kept stronger constraint.
        // When elide_subsumed is false, every exact-path index's constraint is emitted (and
        // the returned covered set is empty, so distance3 also emits everything) -- the
        // pre-optimisation behaviour, kept behind --no-proof-supplemental-subsumption.
        auto prove_exact_path_graphs(const ProcessedGraphsData & graphs, unsigned max_graphs,
            const std::vector<std::pair<int, unsigned>> & exact_path_index_and_slot, unsigned exact_path_1_slot,
            bool elide_subsumed) -> std::set<std::pair<int, int>>;
        auto prove_distance3_graphs(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned slot,
            const std::set<std::pair<int, int>> & covered_by_exact_path) -> void;
        auto prove_extra_shape(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned slot) -> void;

        // A degree/NDS check needs the graph-g adjacency constraint for head (p->t, q). If
        // subsumption elision dropped it, re-derive it (a weakening of the kept stronger
        // constraint) so the check can cite it; record it so it can be deleted afterwards.
        // No-op if the constraint is still present (it was the kept one, or elision is off).
        auto ensure_supplemental_adjacency(const ProcessedGraphsData & graphs, unsigned max_graphs,
            int g, int p, int q, int t) -> void;
        // Delete every adjacency line ensure_supplemental_adjacency created since the last call.
        auto forget_transient_supplemental_adjacencies() -> void;

        // Materialise every pending supplemental adjacency derivation whose antecedent is
        // (p,t). The searcher calls this when p->t is assigned (branch or unit propagation)
        // and when forward-checking removes t from dom(p). Mid-search the derivations scratch
        // one level above the search and the @label persists at level 0; this restores the
        // search's active level once for the batch.
        auto materialise_adjacency_for(int p, int t) -> void;

        // The same, but only the constraints saying where q can be when p maps to t.
        auto materialise_adjacency_between(int p, int q, int t) -> void;

        // Which of p's neighbours in graph pair g to use to show that t has too few: one more
        // than t has will do, so prefer those whose adjacency constraints are already there.
        [[nodiscard]] auto enough_neighbours(int g, int p, const std::vector<int> & n_p, int t, const std::vector<int> & n_t) const -> std::vector<int>;

        // Whether any supplemental is still pending; lets the searcher skip its per-removal
        // bookkeeping once everything has been materialised.
        [[nodiscard]] auto has_pending_supplementals() const -> bool;

        // Local-injectivity analogue of the injectivity constraints: for each pattern vertex
        // v and target t, at most one neighbour of v maps to t (phi restricted to N(v) is
        // injective). Emitted into the OPB model; the labels are cited by the degree, NDS
        // and exact-path derivations in place of the global injectivity ones.
        auto create_locally_injective_constraints(const InputGraph & pattern, const InputGraph & target) -> void;
        [[nodiscard]] auto is_locally_injective() const -> bool;
        [[nodiscard]] auto locally_injective_label(int p, int t) const -> const std::string &;

        // The pattern has more vertices than the target, so injectivity is impossible: a
        // Hall violator summing every at-least-one-value constraint against every
        // injectivity constraint. Emitted from here rather than Proof because it is the
        // homomorphism model's own argument; Proof just owns the labels it cites.
        auto failure_due_to_pattern_bigger_than_target() -> void;

        // Search-trace logging. These used to live on Proof and take NamedVertex pairs,
        // which meant every call site marshalled through
        // HomomorphismModel::pattern_vertex_for_proof / target_vertex_for_proof even though
        // that mapping is the identity on the index. They are homomorphism-exclusive (the
        // clique and common-subgraph solvers log their own branches), so they belong here,
        // where the name tables already are.
        //
        // A branch decision, and a value forced by unit propagation: both comments.
        auto guessing(int depth, int p, int t) -> void;
        auto unit_propagating(int p, int t) -> void;
        // Propagation wiped a domain under the current assignments: a comment plus the rup
        // nogood ruling the decision set out.
        auto propagation_failure(const std::vector<std::pair<int, int>> & decisions, int p, int t) -> void;
        // Verbose-proof tracing: what an adjacency propagation deleted, and the domains at
        // a given point. Only emitted under --verbose-proofs.
        auto propagated(int p, int t, int g, int n_values, int q) -> void;
        auto show_domains(const std::string & where, const std::vector<std::pair<int, std::vector<int>>> & domains) -> void;

        // Filter-stage conclusions, logged as the domain-initialisation filters fire. These
        // used to be called on the generic Proof directly; routing them through here keeps the
        // homomorphism-specific naming and proof text in the middle layer.
        //
        // Log that pattern vertex p's domain became empty at the named stage (a comment; the
        // unsatisfiability is carried by the constraints already emitted).
        auto initial_domain_is_empty(int p, const std::string & where) -> void;

        // Emit a Hall set / violator refutation: the pattern vertices in lhs collectively have
        // fewer target values (rhs) available than there are of them, so no injective mapping
        // exists. Sums each lhs vertex's at-least-one-value constraint against each rhs target's
        // injectivity constraint. lhs / rhs are pattern / target vertex indices.
        auto emit_hall_set_or_violator(const std::vector<int> & lhs, const std::vector<int> & rhs) -> void;

        // Refute p->t because p has a self-loop that t does not (in graph pair 0): a unit clause
        // ~x_p_t. Idempotent -- prepare() emits these up front and domain initialisation may ask
        // again -- so it records the elimination and no-ops on the second request.
        auto incompatible_by_loops(int p, int t) -> void;

        // Induced, with t having more neighbours than p in the original graph and the sizes
        // equal: then p has more non-neighbours than t, and they must go to distinct
        // non-neighbours of t. co_p are (enough of) p's non-neighbours other than p, and co_t
        // are the values the induced non-adjacency rows leave them, t's non-neighbours (with t
        // itself when it has no loop).
        auto incompatible_by_non_degrees(int p, const std::vector<int> & co_p, int t, const std::vector<int> & co_t) -> void;

        // Induced, equal sizes, undirected: t has more neighbours than p in graph g > 0, or a
        // higher x'th neighbourhood degree in graph g. Proved by the degree or NDS pigeonhole
        // run on the inverse mapping. Returns false, having emitted nothing, if slot g has no
        // reverse derivation (or the graphs are directed), which leaves the removal unproved.
        auto incompatible_by_reverse_degrees(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned g, int p, int t) -> bool;
        auto incompatible_by_reverse_nds(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned g, int p, int t,
            unsigned x) -> bool;

        // Refute p->t by a degree pigeonhole in graph pair g: mapping p to t would need p's n_p
        // neighbours to occupy distinct neighbours of t (n_t), but there are too few. Sums the
        // graph-g adjacency constraint for each neighbour against the (local-)injectivity
        // constraints, and records the elimination for a later NDS check to cite.
        auto incompatible_by_degrees(int g, int p, const std::vector<int> & n_p, int t, const std::vector<int> & n_t) -> void;

        // p cannot map to t because p has more two-cycles p -> b -> p than t has t -> z -> t:
        // the b's (on an undirected pattern, p's neighbours) would need distinct images among
        // the z's. A supplemental graph's diagonal can record this (on a directed pattern
        // it is not implied by degrees), and then a degree or NDS failure that counts p
        // among its own neighbours is proved this way instead.
        auto incompatible_by_cycles(int g, int p, int t, const std::vector<int> & bs, const std::vector<int> & zs) -> void;

        // p cannot map to t because a directed pattern has a three-cycle p -> a -> b -> p and
        // t is on no closed walk of length three: wherever a goes, at some u after t, b would
        // need to be both after u and before t. Distance-3 rows record such a cycle on the
        // diagonal. us are the out-neighbours of t, which must not include t.
        auto incompatible_by_three_cycle(int g, int p, int t, int a, int b, const std::vector<int> & us) -> void;

        // Refute p->t by a neighbourhood-degree-sequence pigeonhole in graph pair g: the failing
        // prefix p_subsequence of p's neighbours (sorted by degree) cannot fit the corresponding
        // targets t_subsequence, given the already-eliminated cells for t_remaining. Sums the
        // adjacency constraints, the (local-)injectivity constraints down the square, and the
        // eliminations to the right of and below it.
        auto incompatible_by_nds(int g, int p, int t, const std::vector<int> & p_subsequence,
            const std::vector<int> & t_subsequence, const std::vector<int> & t_remaining) -> void;

        // Prove that pattern vertex p cannot map to target tt, because p sits in a bigger
        // clique (in graph pair g) than tt does. Runs the clique solver with proof
        // extension over tt's neighbourhood to certify the bound.
        auto prove_no_clique(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned pattern_size,
            unsigned target_size, const HomomorphismParams & params, unsigned g, int p, int tt) -> void;

        // The pattern is a simple clique, so the solver hands the problem to the clique
        // solver, run in decision mode on the target's (|pattern|-1)-core. Set the proof up so
        // that the clique solver's own proof checks against this model: introduce, for each
        // target vertex t, a variable "t is used", reified as exactly the number of pattern
        // vertices mapped to t (which is zero or one, by injectivity, or because two adjacent
        // pattern vertices cannot share a loopless image); rule out each vertex peeled off the
        // core, in removal_order, by a degree pigeonhole; derive the clique objective "at least
        // |pattern| core vertices are used"; and register a derivation of the non-edge "t and u
        // are not both used", for the clique solver to call on demand. The clique solver's
        // vertex i is core[i]. Every pattern vertex is adjacent to every other, so p -> t forces
        // every other pattern vertex into N(t), which is what all of this rests on.
        auto prepare_clique_shortcut(const InputGraph & pattern, const InputGraph & target,
            const std::vector<int> & removal_order, const std::vector<int> & core) -> void;
    };
}

#endif
