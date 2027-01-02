#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_HOMOMORPHISM_MODEL_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_HOMOMORPHISM_MODEL_HH 1

#include <gss/formats/input_graph.hh>
#include <gss/homomorphism.hh>
#include <gss/innards/automorphisms.hh>
#include <gss/innards/homomorphism_domain.hh>
#include <gss/innards/permutation_group.hh>
#include <gss/innards/proof.hh>
#include <gss/innards/svo_bitset.hh>

#include <chrono>
#include <memory>

namespace gss::innards
{
    class HomomorphismProofs;

    class HomomorphismModel
    {
    private:
        struct Imp;
        std::unique_ptr<Imp> _imp;

        // The public constructor delegates here, having worked out how many exact-path
        // graphs are worth building, because that fixes max_graphs.
        HomomorphismModel(const InputGraph & target, const InputGraph & pattern, const HomomorphismParams & params,
            const std::shared_ptr<Proof> & proof, HomomorphismProofs * proofs, unsigned exact_path_graphs);

        auto _check_degree_compatibility(
            int p,
            int t,
            unsigned graphs_to_consider,
            std::vector<std::vector<std::vector<int>>> & patterns_ndss,
            std::vector<std::vector<std::optional<std::vector<int>>>> & targets_ndss,
            bool do_not_do_nds_yet) const -> bool;

        auto _check_loop_compatibility(int p, int t) const -> bool;

        auto _check_label_compatibility(int p, int t) const -> bool;

        auto _check_clique_compatibility(int p, int t) const -> bool;

        // Remove everything but the assumed values from each domain that has an assumption.
        auto _apply_assumptions(std::vector<HomomorphismDomain> & domains) const -> bool;

        // Whether supplemental graphs that can do nothing may be dropped (see
        // _drop_useless_supplementals).
        auto _may_drop_useless_supplementals() const -> bool;

        // Empty the pattern side of supplemental graph g, and record that it is dropped.
        auto _drop_supplemental(unsigned g) -> void;

        // Whether every pattern row of supplemental graph g is empty.
        auto _pattern_side_is_empty(unsigned g) const -> bool;

        // Empty the pattern side of each supplemental graph that cannot remove a value that
        // the other graphs would not, so that nothing filters or propagates on it.
        auto _drop_useless_supplementals() -> void;

    public:
        using PatternAdjacencyBitsType = uint8_t;

        const unsigned max_graphs;
        unsigned pattern_size, target_size;

        auto has_less_thans() const -> bool;
        auto has_occur_less_thans() const -> bool;

        // The pattern vertices that this one has an edge in either direction with, or a less than
        // constraint: everything that it is related to other than by injectivity.
        auto pattern_related_row(int p) const -> SVOBitset;
        std::vector<std::pair<unsigned, unsigned>> pattern_less_thans_in_convenient_order, target_occur_less_thans_in_convenient_order;

        // The params of the same names, decoded.
        std::vector<unsigned> branch_first_on, branch_assigning_first;
        std::vector<std::pair<unsigned, unsigned>> assumptions;

        // Generators for the pattern's automorphisms, if we are to use them, and how long they
        // took to find.
        std::vector<Permutation> pattern_automorphisms, target_automorphisms;

        // With Symmetries::Order, in place of the pattern's generators: each vertex has to be at a
        // lower value than the others in its orbit, which are among pattern_less_thans too.
        std::vector<OrbitInChain> pattern_orbits_to_order;
        std::chrono::microseconds pattern_automorphisms_time{0}, target_automorphisms_time{0};

        HomomorphismModel(const InputGraph & target, const InputGraph & pattern, const HomomorphismParams & params,
            const std::shared_ptr<Proof> & proof, HomomorphismProofs * proofs);
        ~HomomorphismModel();

        auto pattern_vertex_for_proof(int v) const -> NamedVertex;
        auto target_vertex_for_proof(int v) const -> NamedVertex;

        // The solver-proofs middle layer (nullptr when not proving), so the searcher can
        // drive lazy supplemental materialisation on assignment / forward-check removal.
        [[nodiscard]] auto proofs() const -> HomomorphismProofs *;

        auto prepare() -> bool;

        // Build the supplemental graphs (exact-path, distance-3, …) into their slots and,
        // when proving, derive them. prepare() calls this itself unless staging is on, in
        // which case the staged solve driver calls it after a first bounded search round.
        // Precondition: prepare() has run and the original-graph self-loops are present.
        auto build_supplemental_graphs() -> void;

        // Tighten already-initialised domains using the supplemental graphs and NDS (the
        // filtering deferred past Stage 1 under staging), emitting the new prunings to the
        // proof. Returns false if a domain wipes out. Precondition: build_supplemental_graphs().
        auto tighten_domains_with_supplementals(std::vector<HomomorphismDomain> & domains) const -> bool;

        auto pattern_adjacency_bits(int p, int q) const -> PatternAdjacencyBitsType;
        auto pattern_graph_row(int g, int p) const -> const SVOBitset &;

        // The pattern vertices that have an edge *to* p, in the original graph: the row for
        // an undirected pattern, its reverse for a directed one. Local injectivity is the
        // caller -- it asks whether two pattern vertices share a predecessor (issue #96).
        auto pattern_in_neighbour_row(int p) const -> const SVOBitset &;
        auto target_graph_row(int g, int t) const -> const SVOBitset &;

        auto forward_target_graph_row(int t) const -> const SVOBitset &;
        auto reverse_target_graph_row(int t) const -> const SVOBitset &;

        auto pattern_degree(int g, int p) const -> unsigned;
        auto target_degree(int g, int t) const -> unsigned;
        auto largest_target_degree() const -> unsigned;

        auto has_vertex_labels() const -> bool;
        auto has_edge_labels() const -> bool;
        auto directed() const -> bool;
        auto pattern_vertex_label(int p) const -> int;
        auto target_vertex_label(int p) const -> int;
        auto pattern_edge_label(int p, int q) const -> int;
        auto target_edge_label(int t, int u) const -> int;

        auto pattern_has_loop(int p) const -> bool;
        auto target_has_loop(int t) const -> bool;

        // When stage1 is true (staging), only the original graph is considered and NDS is
        // skipped -- the cheapest filtering, run before any supplemental graph is built.
        auto initialise_domains(std::vector<HomomorphismDomain> & domains, bool stage1 = false) const -> bool;

        auto add_extra_stats(std::list<std::string> &) const -> void;
    };
}

#endif
