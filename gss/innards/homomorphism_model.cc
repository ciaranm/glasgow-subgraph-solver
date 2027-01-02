#include <gss/clique.hh>
#include <gss/configuration.hh>
#include <gss/innards/automorphisms.hh>
#include <gss/innards/clique_size_constraints.hh>
#include <gss/innards/filter_activations.hh>
#include <gss/innards/graph_traits.hh>
#include <gss/innards/homomorphism_model.hh>
#include <gss/innards/homomorphism_proofs.hh>
#include <gss/innards/homomorphism_traits.hh>
#include <gss/innards/processed_graphs_data.hh>
#include <gss/innards/supplemental_graphs.hh>

#include <algorithm>
#include <chrono>
#include <functional>
#include <iterator>
#include <limits>
#include <list>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace gss;
using namespace gss::innards;

using std::greater;
using std::list;
using std::make_optional;
using std::make_shared;
using std::make_unique;
using std::map;
using std::max;
using std::nullopt;
using std::optional;
using std::pair;
using std::set;
using std::shared_ptr;
using std::string;
using std::string_view;
using std::stringstream;
using std::to_string;
using std::vector;

using std::chrono::duration_cast;
using std::chrono::milliseconds;
using std::chrono::steady_clock;

namespace
{
    // One entry of the shape-graph plan: a supplemental graph (or run of graphs) to
    // build, in build order. The plan is the single source of truth for which
    // supplemental graphs the model has -- max_graphs is derived from it (see
    // number_of_shape_graphs) and prepare() builds from it -- so the count, the build
    // order, and the per-graph applicability all live in one place, rather than in a
    // separate count function and a parallel sequence of build blocks that have to be
    // kept in step (dev_docs/preprocessor-refactor.md, S1).
    struct ShapeGraphSpec
    {
        enum class Kind
        {
            ExactPath,
            Distance2,
            Distance3,
            K4,
            ExtraShape
        };

        Kind kind;
        unsigned slot_count;
        const std::tuple<std::unique_ptr<InputGraph>, bool, int> * extra_shape = nullptr;
    };

    // Whether supplemental graphs that can do nothing may be dropped. When the degrees must
    // match exactly, a graph that another dominates can still remove a value by having a
    // target degree that is too large, and an empty one by having any target edges at all.
    // The clique-size filter on supplementals bounds its searches, so dominance is not
    // enough to say that it gives nothing new; it is off by default.
    auto may_drop_useless_supplementals(const HomomorphismParams & params, const InputGraph & pattern, const InputGraph & target) -> bool
    {
        return ! degree_and_nds_are_exact(params, pattern.size(), target.size()) &&
            ! supports_clique_size_constraints_on_supplementals(params, pattern.loopy() || target.loopy(), pattern.directed() || target.directed());
    }

    // How many exact-path graphs to build. Exact-path graph c relates two distinct vertices
    // with at least c common neighbours, and, undirected, a vertex to itself when it has at
    // least c neighbours (loops aside). If no two distinct pattern vertices have c common
    // neighbours, its pattern side is empty but for the diagonal, and its target side has t
    // in T_c(t) whenever T_c(t) is not empty. Then g = c can only remove p from t's domain
    // when p has degree at least c and t degree less than c, which the original graph's
    // degree check removes first, so it is one that
    // HomomorphismModel::_drop_useless_supplementals would drop. Since that is known from
    // the pattern alone, those graphs are not allocated at all.
    auto exact_path_graphs_needed(const HomomorphismParams & params, const InputGraph & pattern, const InputGraph & target) -> unsigned
    {
        unsigned wanted = params.number_of_exact_path_graphs;
        if (! supports_exact_path_graphs(params, pattern.loopy() || target.loopy()) || ! may_drop_useless_supplementals(params, pattern, target) ||
            pattern.directed() || target.directed())
            return wanted;

        unsigned size = pattern.size(), largest = 0;
        vector<vector<int>> neighbours(size);
        pattern.for_each_edge([&](int f, int t, string_view) {
            if (f != t)
                neighbours[f].push_back(t);
        });
        vector<unsigned> count(size, 0);
        vector<unsigned> touched;
        for (unsigned s = 0; s < size && largest < wanted; ++s) {
            for (auto c : neighbours[s])
                for (auto t : neighbours[c])
                    if (unsigned(t) != s && 0 == count[t]++)
                        touched.push_back(t);
            for (auto t : touched) {
                largest = max(largest, count[t]);
                count[t] = 0;
            }
            touched.clear();
        }
        return std::min(wanted, largest);
    }

    auto make_shape_graph_plan(const HomomorphismParams & params, bool has_loops, bool directed, unsigned exact_path_graphs) -> vector<ShapeGraphSpec>
    {
        vector<ShapeGraphSpec> plan;
        if (supports_exact_path_graphs(params, has_loops) && exact_path_graphs > 0)
            plan.push_back({ShapeGraphSpec::Kind::ExactPath, exact_path_graphs});
        if (supports_distance2_graphs(params, has_loops))
            plan.push_back({ShapeGraphSpec::Kind::Distance2, 1});
        if (supports_distance3_graphs(params))
            plan.push_back({ShapeGraphSpec::Kind::Distance3, 1});
        if (supports_k4_graphs(params, has_loops, directed))
            plan.push_back({ShapeGraphSpec::Kind::K4, 1});
        if (supports_extra_shapes(params))
            for (auto & shape : params.extra_shapes)
                plan.push_back({ShapeGraphSpec::Kind::ExtraShape, 1, &shape});
        return plan;
    }

    // The original graph plus every slot the plan allocates: this is the bitset stride
    // (max_graphs), computed once at construction so the graph rows can be sized.
    auto number_of_shape_graphs(const HomomorphismParams & params, bool has_loops, bool directed, unsigned exact_path_graphs) -> unsigned
    {
        unsigned n = 1;
        for (const auto & spec : make_shape_graph_plan(params, has_loops, directed, exact_path_graphs))
            n += spec.slot_count;
        return n;
    }

}

struct HomomorphismModel::Imp
{
    const HomomorphismParams & params;
    shared_ptr<Proof> proof;

    // The recoded graphs and everything derived from them (see processed_graphs_data.hh).
    ProcessedGraphsData graphs;

    // for each pattern vertex, those it has a less than constraint with either way, if there are any
    vector<SVOBitset> pattern_less_than_partners;
    bool has_less_thans = false, has_occur_less_thans = false;

    // The supplemental graphs dropped by _drop_useless_supplementals, by name, and by slot
    // (so that the degree and NDS checks can pass over them).
    vector<pair<unsigned, string>> dropped_supplemental_graph_names;
    vector<char> dropped;

    // The exact-path graphs that were not worth allocating a slot for, by name.
    vector<string> unallocated_exact_path_graph_names;

    // How many exact-path graphs are built (see exact_path_graphs_needed).
    unsigned exact_path_graphs = 0;

    // Whether supplemental graphs that can do nothing may be dropped (see
    // may_drop_useless_supplementals).
    bool may_drop_useless_supplementals = false;

    // The solver-proofs middle layer (owns vertex naming + hom-specific derivations).
    // Non-owning: it is created and owned by the solve pipeline (so it can emit the model
    // before the model is built) and outlives this object. Null when proof logging is off.
    HomomorphismProofs * proofs = nullptr;

    // Clique-size filtering caches (see clique_size_constraints.hh); mutable because the
    // sizes are computed lazily during the const domain-compatibility checks.
    mutable CliqueSizeData clique_data;

    // What the initial-domain filters removed (see filter_activations.hh). Mutable for the
    // same reason, and only written when params.record_filter_activations is set.
    mutable FilterActivations filter_activations;

    Imp(const HomomorphismParams & p, const std::shared_ptr<Proof> & r, HomomorphismProofs * pr, unsigned max_graphs) :
        params(p),
        proof(r),
        proofs(pr),
        filter_activations(max_graphs)
    {
    }
};

HomomorphismModel::HomomorphismModel(const InputGraph & target, const InputGraph & pattern, const HomomorphismParams & params,
    const std::shared_ptr<Proof> & proof, HomomorphismProofs * proofs) :
    HomomorphismModel(target, pattern, params, proof, proofs, exact_path_graphs_needed(params, pattern, target))
{
}

HomomorphismModel::HomomorphismModel(const InputGraph & target, const InputGraph & pattern, const HomomorphismParams & params,
    const std::shared_ptr<Proof> & proof, HomomorphismProofs * proofs, unsigned exact_path_graphs) :
    _imp(make_unique<Imp>(params, proof, proofs,
        number_of_shape_graphs(params, pattern.loopy() || target.loopy(), pattern.directed() || target.directed(), exact_path_graphs))),
    max_graphs(number_of_shape_graphs(params, pattern.loopy() || target.loopy(), pattern.directed() || target.directed(), exact_path_graphs)),
    pattern_size(pattern.size()),
    target_size(target.size())
{
    _imp->graphs.has_loops = pattern.loopy() || target.loopy();
    _imp->exact_path_graphs = exact_path_graphs;
    _imp->may_drop_useless_supplementals = may_drop_useless_supplementals(params, pattern, target);
    if (supports_exact_path_graphs(params, _imp->graphs.has_loops))
        for (int c = exact_path_graphs + 1; c <= params.number_of_exact_path_graphs; ++c)
            _imp->unallocated_exact_path_graph_names.push_back("exact_path_" + to_string(c));

    _imp->graphs.patterns_degrees.resize(max_graphs);
    _imp->graphs.targets_degrees.resize(max_graphs);
    _imp->dropped.assign(max_graphs, 0);

    if (max_graphs > 8 * sizeof(PatternAdjacencyBitsType))
        throw UnsupportedConfiguration{"Supplemental graphs won't fit in the chosen bitset size"};

    // An undirected graph is a digraph with both arcs, so if either graph is directed, the
    // model is: an undirected pattern edge needs both arcs in a directed target, and an
    // undirected pattern non-edge, under induced, needs neither. The undirected propagation
    // path reads a single target row and so checks only one of each pair.
    _imp->graphs.directed = pattern.directed() || target.directed();

    // recode pattern to a bit graph, and strip out loops
    _imp->graphs.pattern_graph_rows.resize(pattern_size * max_graphs, SVOBitset(pattern_size, 0));
    _imp->graphs.pattern_loops.resize(pattern_size);
    for (unsigned i = 0; i < pattern_size; ++i) {
        for (unsigned j = 0; j < pattern_size; ++j) {
            if (pattern.adjacent(i, j)) {
                if (i == j)
                    _imp->graphs.pattern_loops[i] = 1;
                else
                    _imp->graphs.pattern_graph_rows[i * max_graphs + 0].set(j);
            }
        }
    }

    // re-encode and store pattern labels
    map<string, int> vertex_labels_map;
    int next_vertex_label = 1;
    if (pattern.has_vertex_labels()) {
        for (unsigned i = 0; i < pattern_size; ++i) {
            if (vertex_labels_map.emplace(pattern.vertex_label(i), next_vertex_label).second)
                ++next_vertex_label;
        }

        _imp->graphs.pattern_vertex_labels.resize(pattern_size);
        for (unsigned i = 0; i < pattern_size; ++i)
            _imp->graphs.pattern_vertex_labels[i] = vertex_labels_map.find(string{pattern.vertex_label(i)})->second;
    }

    // re-encode and store edge labels
    map<string, int> edge_labels_map;
    int next_edge_label = 1;
    if (pattern.has_edge_labels()) {
        _imp->graphs.pattern_edge_labels.resize(pattern_size * pattern_size);
        for (unsigned i = 0; i < pattern_size; ++i)
            for (unsigned j = 0; j < pattern_size; ++j)
                if (pattern.adjacent(i, j)) {
                    auto r = edge_labels_map.emplace(pattern.edge_label(i, j), next_edge_label);
                    if (r.second)
                        ++next_edge_label;
                    _imp->graphs.pattern_edge_labels[i * pattern_size + j] = r.first->second;
                }
    }

    // recode target to a bit graph, and take out loops
    _imp->graphs.target_graph_rows.resize(target_size * max_graphs, SVOBitset{target_size, 0});
    _imp->graphs.target_loops.resize(target_size);
    target.for_each_edge([&](int f, int t, string_view) {
        if (f == t)
            _imp->graphs.target_loops[f] = 1;
        else
            _imp->graphs.target_graph_rows[f * max_graphs + 0].set(t);
    });

    // If directed, do both directions. Edge-labelled graphs need these too, even
    // when undirected: the searcher's label check has to compare the forward and
    // reverse labels of each edge separately, so it always takes the directed
    // branch of propagate_adjacency_constraints() once there are edge labels.
    if (_imp->graphs.directed || pattern.has_edge_labels()) {
        _imp->graphs.forward_target_graph_rows.resize(target_size, SVOBitset{target_size, 0});
        _imp->graphs.reverse_target_graph_rows.resize(target_size, SVOBitset{target_size, 0});
        target.for_each_edge([&](int f, int t, string_view) {
            if (f != t) {
                _imp->graphs.forward_target_graph_rows[f].set(t);
                _imp->graphs.reverse_target_graph_rows[t].set(f);
            }
        });
    }

    // target vertex labels
    if (pattern.has_vertex_labels()) {
        for (unsigned i = 0; i < target_size; ++i) {
            if (vertex_labels_map.emplace(target.vertex_label(i), next_vertex_label).second)
                ++next_vertex_label;
        }

        _imp->graphs.target_vertex_labels.resize(target_size);
        for (unsigned i = 0; i < target_size; ++i)
            _imp->graphs.target_vertex_labels[i] = vertex_labels_map.find(string{target.vertex_label(i)})->second;
    }

    // target edge labels
    if (pattern.has_edge_labels()) {
        _imp->graphs.target_edge_labels.resize(target_size * target_size);
        target.for_each_edge([&](int f, int t, string_view l) {
            auto r = edge_labels_map.emplace(l, next_edge_label);
            if (r.second)
                ++next_edge_label;

            _imp->graphs.target_edge_labels[f * target_size + t] = r.first->second;
        });
    }

    for (auto & p : _imp->params.branch_first_on)
        branch_first_on.push_back(vertex_from_user(pattern, p, "pattern"));
    for (auto & t : _imp->params.branch_assigning_first)
        branch_assigning_first.push_back(vertex_from_user(target, t, "target"));
    for (auto & [p, t] : _imp->params.assumptions)
        assumptions.emplace_back(vertex_from_user(pattern, p, "pattern"), vertex_from_user(target, t, "target"));

    auto find_automorphisms = [](Symmetries symmetries, const InputGraph & graph, vector<Permutation> & automorphisms, std::chrono::microseconds & time) {
        if (Symmetries::Ignore == symmetries)
            return;
        auto start = std::chrono::steady_clock::now();
        automorphisms = automorphism_generators(graph);
        time = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now() - start);
    };
    if (Symmetries::Order == _imp->params.pattern_symmetries) {
        auto start = std::chrono::steady_clock::now();
        pattern_orbits_to_order = orbits_in_stabiliser_chain(pattern);
        pattern_automorphisms_time = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now() - start);
        // (which is a convenient order)
        for (auto & orbit : pattern_orbits_to_order)
            for (auto & [other, _] : orbit.others)
                pattern_less_thans_in_convenient_order.emplace_back(orbit.vertex, other);
        _imp->has_less_thans = ! pattern_less_thans_in_convenient_order.empty();
    }
    else
        find_automorphisms(_imp->params.pattern_symmetries, pattern, pattern_automorphisms, pattern_automorphisms_time);
    find_automorphisms(_imp->params.target_symmetries, target, target_automorphisms, target_automorphisms_time);

    // pattern less than constraints
    if (! _imp->params.pattern_less_constraints.empty()) {
        _imp->has_less_thans = true;
        list<pair<unsigned, unsigned>> pattern_less_thans_in_wrong_order;
        for (auto & [a, b] : _imp->params.pattern_less_constraints) {
            auto a_decoded = vertex_from_user(pattern, a, "pattern"), b_decoded = vertex_from_user(pattern, b, "pattern");
            pattern_less_thans_in_wrong_order.emplace_back(a_decoded, b_decoded);
        }

        // put them in a convenient order, so we don't need a propagation loop
        while (! pattern_less_thans_in_wrong_order.empty()) {
            bool loop_detect = true;
            set<unsigned> cannot_order_yet;
            for (auto & [_, b] : pattern_less_thans_in_wrong_order)
                cannot_order_yet.emplace(b);
            for (auto p = pattern_less_thans_in_wrong_order.begin(); p != pattern_less_thans_in_wrong_order.end();) {
                if (cannot_order_yet.count(p->first))
                    ++p;
                else {
                    loop_detect = false;
                    pattern_less_thans_in_convenient_order.push_back(*p);
                    pattern_less_thans_in_wrong_order.erase(p++);
                }
            }

            if (loop_detect)
                throw UnsupportedConfiguration{"Pattern less than constraints form a loop"};
        }
    }

    if (_imp->has_less_thans) {
        _imp->pattern_less_than_partners.assign(pattern_size, SVOBitset{unsigned(pattern_size), 0});
        for (auto & [a, b] : pattern_less_thans_in_convenient_order) {
            _imp->pattern_less_than_partners[a].set(b);
            _imp->pattern_less_than_partners[b].set(a);
        }
    }

    // target less than constraints
    if (! _imp->params.target_occur_less_constraints.empty()) {
        _imp->has_occur_less_thans = true;
        list<pair<unsigned, unsigned>> target_occur_less_thans_in_wrong_order;
        for (auto & [a, b] : _imp->params.target_occur_less_constraints) {
            auto a_decoded = vertex_from_user(target, a, "target"), b_decoded = vertex_from_user(target, b, "target");
            target_occur_less_thans_in_wrong_order.emplace_back(a_decoded, b_decoded);
        }

        // put them in a convenient order, so we don't need a propagation loop
        while (! target_occur_less_thans_in_wrong_order.empty()) {
            bool loop_detect = true;
            set<unsigned> cannot_order_yet;
            for (auto & [_, b] : target_occur_less_thans_in_wrong_order)
                cannot_order_yet.emplace(b);
            for (auto t = target_occur_less_thans_in_wrong_order.begin(); t != target_occur_less_thans_in_wrong_order.end();) {
                if (cannot_order_yet.count(t->first))
                    ++t;
                else {
                    loop_detect = false;
                    target_occur_less_thans_in_convenient_order.push_back(*t);
                    target_occur_less_thans_in_wrong_order.erase(t++);
                }
            }

            if (loop_detect)
                throw UnsupportedConfiguration{"Target less than constraints form a loop"};
        }
    }

    // set up the clique-size filtering caches
    init_clique_size_data(_imp->clique_data, params, _imp->graphs.has_loops, _imp->graphs.directed, max_graphs, pattern.size(), target.size());
}

HomomorphismModel::~HomomorphismModel() = default;

auto HomomorphismModel::_check_label_compatibility(int p, int t) const -> bool
{
    if (! has_vertex_labels())
        return true;
    else if (pattern_vertex_label(p) == target_vertex_label(t))
        return true;
    else {
        if (_imp->params.record_filter_activations)
            ++_imp->filter_activations.vertex_labels;
        return false;
    }
}

auto HomomorphismModel::_check_loop_compatibility(int p, int t) const -> bool
{
    if (pattern_has_loop(p) && ! target_has_loop(t)) {
        if (_imp->proof)
            _imp->proofs->incompatible_by_loops(p, t);
        if (_imp->params.record_filter_activations)
            ++_imp->filter_activations.loops;
        return false;
    }
    else if (_imp->params.induced && (pattern_has_loop(p) != target_has_loop(t))) {
        if (_imp->params.record_filter_activations)
            ++_imp->filter_activations.loops;
        return false;
    }
    else if (pattern_has_loop(p) && has_edge_labels() && pattern_edge_label(p, p) != target_edge_label(t, t)) {
        // A self-loop is an edge, and its label has to match like any other edge's. The
        // searcher's edge-label check never sees one: loops are stripped out of the
        // adjacency rows, and forward checking only ever compares a pair of *distinct*
        // pattern vertices. So this is where a loop's label gets checked (issue #92).
        if (_imp->params.record_filter_activations)
            ++_imp->filter_activations.loops;
        return false;
    }

    return true;
}

auto HomomorphismModel::_check_clique_compatibility(int p, int t) const -> bool
{
    if (check_clique_compatibility(_imp->clique_data, _imp->graphs, max_graphs, pattern_size, target_size,
            _imp->params, _imp->proofs, p, t))
        return true;

    if (_imp->params.record_filter_activations)
        ++_imp->filter_activations.cliques;
    return false;
}

auto HomomorphismModel::_check_degree_compatibility(
    int p,
    int t,
    unsigned graphs_to_consider,
    vector<vector<vector<int>>> & patterns_ndss,
    vector<vector<optional<vector<int>>>> & targets_ndss,
    bool do_not_do_nds_yet) const -> bool
{
    if (! degree_and_nds_are_preserved(_imp->params, _imp->graphs.has_loops))
        return true;

    // A supplemental graph can put p in its own row and not t in its own, and a degree or
    // NDS pigeonhole over p's row then has p left over with nowhere to go. On an undirected
    // pattern the original graph's degrees rule such a pair out first, but on a directed one
    // the diagonal counts two-cycles, so prove that directly if there are enough of them.
    auto proved_by_cycles = [&](unsigned g) -> bool {
        if (g == 0 || ! pattern_graph_row(g, p).test(p) || target_graph_row(g, t).test(t))
            return false;
        auto cycles = [&](const SVOBitset & out, const SVOBitset & in, int v) {
            auto row = out;
            row &= in;
            row.reset(v);
            return vector<int>(row.begin(), row.end());
        };
        auto bs = cycles(pattern_graph_row(0, p), _imp->graphs.directed ? pattern_in_neighbour_row(p) : pattern_graph_row(0, p), p);
        auto zs = cycles(_imp->graphs.directed ? forward_target_graph_row(t) : target_graph_row(0, t),
            _imp->graphs.directed ? reverse_target_graph_row(t) : target_graph_row(0, t), t);
        if (bs.size() > zs.size()) {
            _imp->proofs->incompatible_by_cycles(g, p, t, bs, zs);
            return true;
        }

        // a distance-3 row's diagonal can also come from a three-cycle, which is enough when
        // t is on no closed walk of length three (and so neither has a loop nor any two-cycle)
        if (! _imp->graphs.directed || target_has_loop(t))
            return false;
        auto us = forward_target_graph_row(t);
        for (auto u : us) {
            auto both = forward_target_graph_row(u);
            both &= reverse_target_graph_row(t);
            if (both.any())
                return false;
        }
        for (auto a : pattern_graph_row(0, p)) {
            if (int(a) == p)
                continue;
            auto bs3 = pattern_graph_row(0, a);
            bs3 &= pattern_in_neighbour_row(p);
            bs3.reset(p);
            bs3.reset(a);
            if (bs3.any()) {
                _imp->proofs->incompatible_by_three_cycle(g, p, t, int(a), int(*bs3.begin()), vector<int>(us.begin(), us.end()));
                return true;
            }
        }
        return false;
    };

    for (unsigned g = 0; g < graphs_to_consider; ++g) {
        if (_imp->dropped[g])
            continue;
        if (target_degree(g, t) < pattern_degree(g, p)) {
            // not ok, degrees differ
            if (_imp->proof && ! proved_by_cycles(g)) {
                // get the actual neighbours of p and t, in their original terms
                vector<int> n_p, n_t;

                for (auto j : pattern_graph_row(g, p))
                    n_p.push_back(j);
                for (auto j : target_graph_row(g, t))
                    n_t.push_back(j);

                if (! _imp->graphs.has_loops)
                    n_p = _imp->proofs->enough_neighbours(g, p, n_p, t, n_t);

                // the pigeonhole cites the graph-g adjacency constraint for each neighbour;
                // re-derive any that subsumption elision dropped, then delete them again.
                if (_imp->params.prove_supplemental_subsumption)
                    for (int n : n_p)
                        _imp->proofs->ensure_supplemental_adjacency(_imp->graphs, max_graphs, g, p, n, t);

                _imp->proofs->incompatible_by_degrees(g, p, n_p, t, n_t);

                if (_imp->params.prove_supplemental_subsumption)
                    _imp->proofs->forget_transient_supplemental_adjacencies();
            }
            if (_imp->params.record_filter_activations)
                ++_imp->filter_activations.degree[g];
            return false;
        }
        else if (degree_and_nds_are_exact(_imp->params, pattern_size, target_size) && target_degree(g, t) != pattern_degree(g, p)) {
            // not ok, degrees must be exactly the same. Here t has more neighbours than p, so
            // in the original graph, p has more non-neighbours than t (the sizes are equal).
            if (_imp->proof && g == 0) {
                vector<int> co_p, co_t;
                for (unsigned u = 0; u < target_size; ++u)
                    if (! target_graph_row(0, t).test(u))
                        co_t.push_back(int(u));
                // one more than fits, or just as many if t is among them, since p is at t
                bool t_free = ! target_graph_row(0, t).test(t);
                unsigned enough = co_t.size() + (t_free ? 0 : 1);
                for (unsigned q = 0; q < pattern_size && co_p.size() < enough; ++q)
                    if (int(q) != p && ! pattern_graph_row(0, p).test(q))
                        co_p.push_back(int(q));
                _imp->proofs->incompatible_by_non_degrees(p, co_p, t, co_t);
            }
            else if (_imp->proof)
                // and in a supplemental graph, t has more neighbours than p, so with the
                // sizes equal, the inverse mapping fails the degree rule
                _imp->proofs->incompatible_by_reverse_degrees(_imp->graphs, max_graphs, g, p, t);
            if (_imp->params.record_filter_activations)
                ++_imp->filter_activations.degree[g];
            return false;
        }
    }
    if (_imp->params.no_nds || do_not_do_nds_yet)
        return true;

    // full compare of neighbourhood degree sequences
    if (! targets_ndss.at(0).at(t)) {
        for (unsigned g = 0; g < graphs_to_consider; ++g) {
            if (_imp->dropped[g])
                continue;
            targets_ndss.at(g).at(t) = vector<int>{};
            for (auto j : target_graph_row(g, t))
                targets_ndss.at(g).at(t)->push_back(target_degree(g, j));
            sort(targets_ndss.at(g).at(t)->begin(), targets_ndss.at(g).at(t)->end(), greater<int>());
        }
    }

    for (unsigned g = 0; g < graphs_to_consider; ++g) {
        if (_imp->dropped[g])
            continue;
        for (unsigned x = 0; x < patterns_ndss.at(g).at(p).size(); ++x) {
            if (targets_ndss.at(g).at(t)->at(x) < patterns_ndss.at(g).at(p).at(x)) {
                if (_imp->proof && ! proved_by_cycles(g)) {
                    vector<int> p_subsequence, t_subsequence, t_remaining;

                    // need to know the NDS together with the actual vertices. The degrees
                    // must be the ones the sequences above were built from, which leave out
                    // self-loops: a row's count includes the loop that prepare() puts back
                    // into the original graph's rows, and ordering by it can put a loopy
                    // vertex in the wrong place, citing an elimination that never happened.
                    vector<pair<int, int>> p_nds, t_nds;

                    for (auto w : pattern_graph_row(g, p))
                        p_nds.emplace_back(w, pattern_degree(g, w));

                    for (auto w : target_graph_row(g, t))
                        t_nds.emplace_back(w, target_degree(g, w));

                    sort(p_nds.begin(), p_nds.end(), [](const pair<int, int> & a, const pair<int, int> & b) { return a.second > b.second; });
                    sort(t_nds.begin(), t_nds.end(), [](const pair<int, int> & a, const pair<int, int> & b) { return a.second > b.second; });

                    for (unsigned y = 0; y <= x; ++y) {
                        p_subsequence.push_back(p_nds[y].first);
                        t_subsequence.push_back(t_nds[y].first);
                    }
                    for (unsigned y = x + 1; y < t_nds.size(); ++y)
                        t_remaining.push_back(t_nds[y].first);

                    // the NDS pigeonhole cites the graph-g adjacency constraint for each
                    // pattern vertex in the failing subsequence; re-derive any that
                    // subsumption elision dropped, then delete them again.
                    if (_imp->params.prove_supplemental_subsumption)
                        for (int n : p_subsequence)
                            _imp->proofs->ensure_supplemental_adjacency(_imp->graphs, max_graphs, g, p, n, t);

                    _imp->proofs->incompatible_by_nds(g, p, t, p_subsequence, t_subsequence, t_remaining);

                    if (_imp->params.prove_supplemental_subsumption)
                        _imp->proofs->forget_transient_supplemental_adjacencies();
                }
                if (_imp->params.record_filter_activations)
                    ++_imp->filter_activations.nds;
                return false;
            }
            else if (degree_and_nds_are_exact(_imp->params, pattern_size, target_size) && targets_ndss.at(g).at(t)->at(x) != patterns_ndss.at(g).at(p).at(x)) {
                // t's sequence is the higher one here, so the inverse mapping fails NDS
                if (_imp->proof)
                    _imp->proofs->incompatible_by_reverse_nds(_imp->graphs, max_graphs, g, p, t, x);
                if (_imp->params.record_filter_activations)
                    ++_imp->filter_activations.nds;
                return false;
            }
        }
    }

    return true;
}

auto HomomorphismModel::initialise_domains(vector<HomomorphismDomain> & domains, bool stage1) const -> bool
{
    // Under staging, Stage 1 considers only the original graph (supplementals are not built
    // yet) and skips NDS -- the cheapest filtering. tighten_domains_with_supplementals adds
    // the supplemental degrees and NDS later.
    unsigned max_graphs_for_degree_things = (stage1 || _imp->params.injectivity == Injectivity::LocallyInjective ? 1 : max_graphs);
    bool do_nds = ! stage1;

    /* pattern and target neighbourhood degree sequences */
    vector<vector<vector<int>>> patterns_ndss(max_graphs_for_degree_things);
    vector<vector<optional<vector<int>>>> targets_ndss(max_graphs_for_degree_things);

    if (do_nds && degree_and_nds_are_preserved(_imp->params, _imp->graphs.has_loops) && ! _imp->params.no_nds) {
        for (unsigned g = 0; g < max_graphs_for_degree_things; ++g) {
            patterns_ndss.at(g).resize(pattern_size);
            targets_ndss.at(g).resize(target_size);
        }

        for (unsigned g = 0; g < max_graphs_for_degree_things; ++g) {
            if (_imp->dropped[g])
                continue;
            for (unsigned i = 0; i < pattern_size; ++i) {
                for (auto j : pattern_graph_row(g, i))
                    patterns_ndss.at(g).at(i).push_back(pattern_degree(g, j));
                sort(patterns_ndss.at(g).at(i).begin(), patterns_ndss.at(g).at(i).end(), greater<int>());
            }
        }
    }

    for (unsigned i = 0; i < pattern_size; ++i) {
        domains.at(i).v = i;
        domains.at(i).values.reset();

        for (unsigned j = 0; j < target_size; ++j) {
            bool ok = true;

            if (! _check_label_compatibility(i, j))
                ok = false;
            else if (! _check_loop_compatibility(i, j))
                ok = false;
            else if (! _check_degree_compatibility(i, j, max_graphs_for_degree_things, patterns_ndss, targets_ndss, stage1 || _imp->proof.get()))
                ok = false;
            else if (! _check_clique_compatibility(i, j))
                ok = false;

            if (ok)
                domains.at(i).values.set(j);
        }

        domains.at(i).count = domains.at(i).values.count();
        if (0 == domains.at(i).count) {
            if (_imp->proof)
                _imp->proofs->initial_domain_is_empty(domains.at(i).v, "compatibility stage");
            return false;
        }
    }

    // for proof logging, we need degree information before we can output nds proofs
    if (do_nds && _imp->proof && degree_and_nds_are_preserved(_imp->params, _imp->graphs.has_loops) && ! _imp->params.no_nds) {
        for (unsigned i = 0; i < pattern_size; ++i) {
            domains.at(i).count -= domains.at(i).values.reset_if([&](unsigned j) {
                return ! _check_degree_compatibility(i, j, max_graphs_for_degree_things, patterns_ndss, targets_ndss, false);
            });
            if (0 == domains.at(i).count) {
                if (_imp->proof)
                    _imp->proofs->initial_domain_is_empty(domains.at(i).v, "nds stage");
                return false;
            }
        }
    }

    // After the filters, not before: the proof of an NDS elimination cites the degree
    // eliminations, so those have to have been made as if nothing were assumed.
    if (! _apply_assumptions(domains))
        return false;

    // quick sanity check that we have enough values
    if (is_nonshrinking(_imp->params)) {
        SVOBitset domains_union{target_size, 0};
        for (auto & d : domains)
            domains_union |= d.values;

        unsigned domains_union_popcount = domains_union.count();
        if (domains_union_popcount < unsigned(pattern_size)) {
            if (_imp->proof) {
                vector<int> hall_lhs, hall_rhs;
                for (auto & d : domains)
                    hall_lhs.push_back(d.v);
                for (auto v : domains_union)
                    hall_rhs.push_back(v);
                _imp->proofs->emit_hall_set_or_violator(hall_lhs, hall_rhs);
            }
            return false;
        }
    }

    for (auto & d : domains) {
        d.count = d.values.count();
        if (0 == d.count && _imp->proof) {
            _imp->proofs->initial_domain_is_empty(d.v, "post-initialisation stage");
            return false;
        }
    }

    return true;
}

auto HomomorphismModel::_apply_assumptions(vector<HomomorphismDomain> & domains) const -> bool
{
    // There is nothing to derive in a proof: each assumption is an assertion that its
    // assignment is made, and the at-most-one-value constraint propagates the rest away.
    for (auto & [p, t] : assumptions) {
        auto & d = domains.at(p);
        bool possible = d.values.test(t);
        d.values.reset();
        if (possible)
            d.values.set(t);
        d.count = possible ? 1 : 0;
        if (! possible) {
            if (_imp->proof)
                _imp->proofs->initial_domain_is_empty(p, "assumptions stage");
            return false;
        }
    }

    return true;
}

auto HomomorphismModel::tighten_domains_with_supplementals(vector<HomomorphismDomain> & domains) const -> bool
{
    // The filtering Stage 1 deferred: supplemental-graph degrees (g >= 1) and NDS. Applied
    // as a tightening of the already-initialised domains -- only values still present are
    // tested, so only the newly-failing prunings are emitted (the Stage-1 g=0 degree
    // prunings are not re-emitted). Mirrors initialise_domains' two-pass (degree then NDS)
    // structure so the proof ordering is the proven-good one.
    unsigned max_graphs_for_degree_things = (_imp->params.injectivity == Injectivity::LocallyInjective ? 1 : max_graphs);

    vector<vector<vector<int>>> patterns_ndss(max_graphs_for_degree_things);
    vector<vector<optional<vector<int>>>> targets_ndss(max_graphs_for_degree_things);

    if (degree_and_nds_are_preserved(_imp->params, _imp->graphs.has_loops) && ! _imp->params.no_nds) {
        for (unsigned g = 0; g < max_graphs_for_degree_things; ++g) {
            patterns_ndss.at(g).resize(pattern_size);
            targets_ndss.at(g).resize(target_size);
        }

        for (unsigned g = 0; g < max_graphs_for_degree_things; ++g) {
            if (_imp->dropped[g])
                continue;
            for (unsigned i = 0; i < pattern_size; ++i) {
                for (auto j : pattern_graph_row(g, i))
                    patterns_ndss.at(g).at(i).push_back(pattern_degree(g, j));
                sort(patterns_ndss.at(g).at(i).begin(), patterns_ndss.at(g).at(i).end(), greater<int>());
            }
        }
    }

    // pass 1: degrees over all graphs (NDS deferred when proving, so degree prunings precede
    // NDS ones, as in initialise_domains). The g=0 degrees were already applied in Stage 1,
    // so only the supplemental (g >= 1) degrees can newly fire here.
    for (unsigned i = 0; i < pattern_size; ++i) {
        domains.at(i).count -= domains.at(i).values.reset_if([&](unsigned j) {
            return ! _check_degree_compatibility(i, j, max_graphs_for_degree_things, patterns_ndss, targets_ndss, _imp->proof.get());
        });
        if (0 == domains.at(i).count) {
            if (_imp->proof)
                _imp->proofs->initial_domain_is_empty(domains.at(i).v, "supplemental degree stage");
            return false;
        }
    }

    // pass 2 (proof only): NDS, now that the degree prunings are in the proof
    if (_imp->proof && degree_and_nds_are_preserved(_imp->params, _imp->graphs.has_loops) && ! _imp->params.no_nds) {
        for (unsigned i = 0; i < pattern_size; ++i) {
            domains.at(i).count -= domains.at(i).values.reset_if([&](unsigned j) {
                return ! _check_degree_compatibility(i, j, max_graphs_for_degree_things, patterns_ndss, targets_ndss, false);
            });
            if (0 == domains.at(i).count) {
                if (_imp->proof)
                    _imp->proofs->initial_domain_is_empty(domains.at(i).v, "supplemental nds stage");
                return false;
            }
        }
    }

    for (auto & d : domains) {
        d.count = d.values.count();
        if (0 == d.count && _imp->proof) {
            _imp->proofs->initial_domain_is_empty(d.v, "post-supplemental stage");
            return false;
        }
    }

    return true;
}

auto HomomorphismModel::pattern_vertex_for_proof(int v) const -> NamedVertex
{
    return _imp->proofs->pattern_vertex(v);
}

auto HomomorphismModel::target_vertex_for_proof(int v) const -> NamedVertex
{
    return _imp->proofs->target_vertex(v);
}

auto HomomorphismModel::proofs() const -> HomomorphismProofs *
{
    return _imp->proofs;
}

auto HomomorphismModel::prepare() -> bool
{
    if (is_nonshrinking(_imp->params) && (pattern_size > target_size))
        return false;

    _imp->graphs.supplemental_graph_names.push_back("original");

    // Emit every loop-based incompatibility up front, as a unit clause. The target graph
    // rows have self-loops stripped, so the adjacency, supplemental-graph and degree
    // derivations all carry stray "maps to a loopy vertex" terms; having ~x_p_t available
    // as a unit lets unit propagation (and the search-failure rups) discharge them. This
    // also covers the induced loop-mismatch case, which otherwise prunes p->t silently
    // without a proof line (issue #56).
    if (_imp->proof) {
        for (unsigned p = 0; p < pattern_size; ++p)
            for (unsigned t = 0; t < target_size; ++t)
                if ((pattern_has_loop(p) && ! target_has_loop(t)) ||
                    (_imp->params.induced && (pattern_has_loop(p) != target_has_loop(t))))
                    _imp->proofs->incompatible_by_loops(p, t);
    }

    // pattern and target degrees, for the main graph
    _imp->graphs.patterns_degrees.at(0).resize(pattern_size);
    _imp->graphs.targets_degrees.at(0).resize(target_size);

    for (unsigned i = 0; i < pattern_size; ++i)
        _imp->graphs.patterns_degrees.at(0).at(i) = _imp->graphs.pattern_graph_rows[i * max_graphs + 0].count();

    for (unsigned i = 0; i < target_size; ++i)
        _imp->graphs.targets_degrees.at(0).at(i) = _imp->graphs.target_graph_rows[i * max_graphs + 0].count();

    if (global_degree_is_preserved(_imp->params)) {
        vector<pair<int, int>> p_gds, t_gds;
        for (unsigned i = 0; i < pattern_size; ++i)
            p_gds.emplace_back(i, _imp->graphs.patterns_degrees.at(0).at(i));
        for (unsigned i = 0; i < target_size; ++i)
            t_gds.emplace_back(i, _imp->graphs.targets_degrees.at(0).at(i));

        sort(p_gds.begin(), p_gds.end(), [](const pair<int, int> & a, const pair<int, int> & b) { return a.second > b.second; });
        sort(t_gds.begin(), t_gds.end(), [](const pair<int, int> & a, const pair<int, int> & b) { return a.second > b.second; });

        for (unsigned i = 0; i < p_gds.size(); ++i)
            if (p_gds.at(i).second > t_gds.at(i).second) {
                if (_imp->proof) {
                    for (unsigned p = 0; p <= i; ++p) {
                        vector<int> n_p;
                        for (auto j : _imp->graphs.pattern_graph_rows[p_gds.at(p).first * max_graphs + 0])
                            n_p.push_back(j);

                        for (unsigned t = i; t < t_gds.size(); ++t) {
                            vector<int> n_t;
                            for (auto j : _imp->graphs.target_graph_rows[t_gds.at(t).first * max_graphs + 0])
                                n_t.push_back(j);

                            _imp->proofs->incompatible_by_degrees(0, p_gds.at(p).first, n_p, t_gds.at(t).first, n_t);
                        }
                    }

                    vector<int> patterns, targets;
                    for (unsigned p = 0; p <= i; ++p)
                        patterns.push_back(p_gds.at(p).first);
                    for (unsigned t = 0; t < i; ++t)
                        targets.push_back(t_gds.at(t).first);

                    _imp->proofs->emit_hall_set_or_violator(patterns, targets);
                }
                if (_imp->params.record_filter_activations)
                    ++_imp->filter_activations.global_degree;
                return false;
            }
    }

    // largest target degree (over the original graph), needed by the searcher
    for (unsigned i = 0; i < target_size; ++i)
        _imp->graphs.largest_target_degree = max(_imp->graphs.largest_target_degree, _imp->graphs.targets_degrees[0][i]);

    // re-add loops to the original graph (stripped during recoding; the searcher needs them)
    for (unsigned i = 0; i < pattern_size; ++i)
        if (_imp->graphs.pattern_loops[i])
            _imp->graphs.pattern_graph_rows[i * max_graphs + 0].set(i);

    for (unsigned i = 0; i < target_size; ++i)
        if (_imp->graphs.target_loops[i])
            _imp->graphs.target_graph_rows[i * max_graphs + 0].set(i);

    // The forward and reverse target rows need them too, and for the same reason: they are
    // what the directed and edge-labelled instantiations of propagate_adjacency_constraints()
    // read in place of the g=0 row. Without this a pattern edge could never be mapped onto a
    // target self-loop on a directed or edge-labelled instance, so every solution that
    // collapses an edge onto a loop went missing (issue #95).
    if (! _imp->graphs.forward_target_graph_rows.empty())
        for (unsigned i = 0; i < target_size; ++i)
            if (_imp->graphs.target_loops[i]) {
                _imp->graphs.forward_target_graph_rows[i].set(i);
                _imp->graphs.reverse_target_graph_rows[i].set(i);
            }

    // The pattern's in-neighbourhoods, which local injectivity needs (issue #96) and which
    // only a directed pattern needs stored: an undirected row is its own reverse. Built here
    // rather than at recoding time so that the self-loops just restored above are in it --
    // a loop at u puts u into its own out-neighbourhood, so it constrains u's image against
    // its neighbours'.
    if (_imp->graphs.directed) {
        _imp->graphs.pattern_in_neighbour_rows.resize(pattern_size, SVOBitset{pattern_size, 0});
        for (unsigned i = 0; i < pattern_size; ++i)
            for (auto j : _imp->graphs.pattern_graph_rows[i * max_graphs + 0])
                _imp->graphs.pattern_in_neighbour_rows[j].set(i);
    }

    // pattern adjacencies, compressed -- the original graph (g=0) now; the supplemental
    // graphs OR in their own bits in build_supplemental_graphs (which may run later, under
    // staging). The array is zero-initialised, so the two passes compose.
    _imp->graphs.pattern_adjacencies_bits.resize(pattern_size * pattern_size);
    for (unsigned i = 0; i < pattern_size; ++i)
        for (auto j : _imp->graphs.pattern_graph_rows[i * max_graphs + 0])
            _imp->graphs.pattern_adjacencies_bits[i * pattern_size + j] |= (1u << 0);

    // Unless staging, build (and derive) the supplemental graphs now -- unchanged
    // behaviour. Under staging this is deferred to after a first bounded search round.
    if (! _imp->params.staged)
        build_supplemental_graphs();

    return true;
}

auto HomomorphismModel::build_supplemental_graphs() -> void
{
    // The supplemental builders read the original-graph rows, which must be loop-stripped
    // (the same form they were recoded into). prepare() has since re-added the g=0 self-loops,
    // so strip them for the duration of the build and restore them at the end.
    for (unsigned i = 0; i < pattern_size; ++i)
        if (_imp->graphs.pattern_loops[i])
            _imp->graphs.pattern_graph_rows[i * max_graphs + 0].reset(i);
    for (unsigned i = 0; i < target_size; ++i)
        if (_imp->graphs.target_loops[i])
            _imp->graphs.target_graph_rows[i * max_graphs + 0].reset(i);

    unsigned next_pattern_supplemental = 1, next_target_supplemental = 1;

    // Pattern edges (p,q) whose exact-path adjacency constraint was emitted: the distance-3
    // derivation skips these, since its (wider) constraint is subsumed by the exact-path one.
    std::set<std::pair<int, int>> exact_path_covered;

    // Build every supplemental graph the plan registers, in plan order, each into the
    // next free slot(s). The plan also fixes max_graphs, so the bump counters land exactly
    // on max_graphs at the end (checked below). A graph's pattern side is built first: if
    // every slot of a spec has an empty pattern side, it will be dropped, and its target
    // side, which is usually the expensive half, is not built at all.
    auto plan = make_shape_graph_plan(_imp->params, _imp->graphs.has_loops, _imp->graphs.directed, _imp->exact_path_graphs);
    vector<unsigned> first_slots;
    for (const auto & spec : plan) {
        first_slots.push_back(next_pattern_supplemental);
        switch (spec.kind) {
        case ShapeGraphSpec::Kind::ExactPath:
            build_exact_path_graphs(_imp->graphs, pattern_size, next_pattern_supplemental, max_graphs, spec.slot_count, _imp->graphs.directed, false, true);
            break;
        case ShapeGraphSpec::Kind::Distance2:
            build_exact_path_graphs(_imp->graphs, pattern_size, next_pattern_supplemental, max_graphs, 1, _imp->graphs.directed, true, true);
            break;
        case ShapeGraphSpec::Kind::Distance3:
            build_distance3_graphs(_imp->graphs, pattern_size, next_pattern_supplemental, max_graphs, true);
            break;
        case ShapeGraphSpec::Kind::K4:
            build_k4_graphs(_imp->graphs, pattern_size, next_pattern_supplemental, max_graphs, true);
            break;
        case ShapeGraphSpec::Kind::ExtraShape: {
            auto & [shape, injective, count] = *spec.extra_shape;
            build_extra_shape(_imp->graphs, pattern_size, next_pattern_supplemental, max_graphs, _imp->params, *shape, injective, count, true);
        } break;
        }

        bool all_empty = _may_drop_useless_supplementals();
        for (unsigned g = first_slots.back(); all_empty && g < next_pattern_supplemental; ++g)
            all_empty = _pattern_side_is_empty(g);
        if (all_empty) {
            next_target_supplemental += spec.slot_count;
            continue;
        }

        switch (spec.kind) {
        case ShapeGraphSpec::Kind::ExactPath:
            build_exact_path_graphs(_imp->graphs, target_size, next_target_supplemental, max_graphs, spec.slot_count, _imp->graphs.directed, false, false);
            break;
        case ShapeGraphSpec::Kind::Distance2:
            build_exact_path_graphs(_imp->graphs, target_size, next_target_supplemental, max_graphs, 1, _imp->graphs.directed, true, false);
            break;
        case ShapeGraphSpec::Kind::Distance3:
            build_distance3_graphs(_imp->graphs, target_size, next_target_supplemental, max_graphs, false);
            break;
        case ShapeGraphSpec::Kind::K4:
            build_k4_graphs(_imp->graphs, target_size, next_target_supplemental, max_graphs, false);
            break;
        case ShapeGraphSpec::Kind::ExtraShape: {
            auto & [shape, injective, count] = *spec.extra_shape;
            build_extra_shape(_imp->graphs, target_size, next_target_supplemental, max_graphs, _imp->params, *shape, injective, count, false);
        } break;
        }
    }

    // Defensive invariant: every plan slot has now been built, so the bump counters must
    // land on max_graphs (derived from the same plan) and match the recorded names.
    if (next_pattern_supplemental != max_graphs || next_target_supplemental != max_graphs ||
        next_pattern_supplemental != _imp->graphs.supplemental_graph_names.size())
        throw UnsupportedConfiguration{"something has gone wrong with supplemental graph indexing: " + to_string(next_pattern_supplemental) + " " + to_string(next_target_supplemental) + " " + to_string(max_graphs) + " " + to_string(_imp->graphs.supplemental_graph_names.size())};

    // Drop the graphs that can do nothing before anything is derived, so that the proof
    // never mentions them, and so that a kept graph's derivation does not leave a pair to a
    // dropped graph's (the exact-path derivation elides lower graphs' constraints, and the
    // distance-3 one skips the pairs that an exact-path graph covers).
    if (_may_drop_useless_supplementals())
        _drop_useless_supplementals();

    // When proving, derive the graphs through the solver-proofs layer, in plan order. A
    // dropped graph has an empty pattern side, so nothing is derived for it. Its target side
    // is kept: the exact-path derivations read exact-path graph 1's target rows whichever
    // graph they derive.
    if (_imp->proof) {
        for (unsigned i = 0; i < plan.size(); ++i) {
            unsigned base = first_slots[i];
            switch (plan[i].kind) {
            case ShapeGraphSpec::Kind::ExactPath: {
                // exact-path graph g (1..the slot count) was built into slot base + g - 1;
                // pair each index with its slot for the derivation.
                vector<pair<int, unsigned>> exact_path_index_and_slot;
                for (int g = 1; g <= int(plan[i].slot_count); ++g)
                    exact_path_index_and_slot.emplace_back(g, base + g - 1);
                exact_path_covered = _imp->proofs->prove_exact_path_graphs(_imp->graphs, max_graphs, exact_path_index_and_slot, base,
                    _imp->params.prove_supplemental_subsumption);
            } break;
            case ShapeGraphSpec::Kind::Distance3:
                _imp->proofs->prove_distance3_graphs(_imp->graphs, max_graphs, base, exact_path_covered);
                break;
            case ShapeGraphSpec::Kind::ExtraShape:
                _imp->proofs->prove_extra_shape(_imp->graphs, max_graphs, base);
                break;
            case ShapeGraphSpec::Kind::Distance2:
            case ShapeGraphSpec::Kind::K4:
                break;
            }
        }
    }

    // pattern and target degrees, for supplemental graphs
    for (unsigned g = 1; g < max_graphs; ++g) {
        _imp->graphs.patterns_degrees.at(g).resize(pattern_size);
        _imp->graphs.targets_degrees.at(g).resize(target_size);
    }

    for (unsigned g = 1; g < max_graphs; ++g) {
        for (unsigned i = 0; i < pattern_size; ++i)
            _imp->graphs.patterns_degrees.at(g).at(i) = _imp->graphs.pattern_graph_rows[i * max_graphs + g].count();

        for (unsigned i = 0; i < target_size; ++i)
            _imp->graphs.targets_degrees.at(g).at(i) = _imp->graphs.target_graph_rows[i * max_graphs + g].count();
    }

    // restore the original-graph self-loops stripped for the build above
    for (unsigned i = 0; i < pattern_size; ++i)
        if (_imp->graphs.pattern_loops[i])
            _imp->graphs.pattern_graph_rows[i * max_graphs + 0].set(i);
    for (unsigned i = 0; i < target_size; ++i)
        if (_imp->graphs.target_loops[i])
            _imp->graphs.target_graph_rows[i * max_graphs + 0].set(i);

    // OR the supplemental graphs' adjacency bits into the compressed array (g=0 was done
    // in prepare())
    for (unsigned g = 1; g < max_graphs; ++g)
        for (unsigned i = 0; i < pattern_size; ++i)
            for (auto j : _imp->graphs.pattern_graph_rows[i * max_graphs + g])
                _imp->graphs.pattern_adjacencies_bits[i * pattern_size + j] |= (1u << g);
}

namespace
{
    // Whether every bit of a is set in b (the two the same size).
    auto is_subset(const SVOBitset & a, const SVOBitset & b) -> bool
    {
        auto a_words = a.words(), b_words = b.words();
        for (unsigned w = 0, w_end = a.number_of_words(); w < w_end; ++w)
            if (a_words[w] & ~b_words[w])
                return false;
        return true;
    }
}

auto HomomorphismModel::_may_drop_useless_supplementals() const -> bool
{
    return max_graphs > 1 && _imp->may_drop_useless_supplementals;
}

auto HomomorphismModel::_drop_supplemental(unsigned g) -> void
{
    _imp->dropped[g] = 1;
    for (unsigned p = 0; p < pattern_size; ++p)
        _imp->graphs.pattern_graph_rows[p * max_graphs + g].reset();
    _imp->dropped_supplemental_graph_names.emplace_back(g, *std::next(_imp->graphs.supplemental_graph_names.begin(), g));
}

auto HomomorphismModel::_pattern_side_is_empty(unsigned g) const -> bool
{
    for (unsigned p = 0; p < pattern_size; ++p)
        if (_imp->graphs.pattern_graph_rows[p * max_graphs + g].any())
            return false;
    return true;
}

// A supplemental graph g is used in three ways, all through its rows: an adjacency
// constraint (q in P_g(p), p != q, and p at t, puts q in T_g(t), diagonal included, which
// matters without injectivity), degrees (each a row's count, diagonal included), and
// neighbourhood degree sequences (over a row, of those degrees). Each only ever removes a
// value when a pattern row is large or a target row small, so g gives nothing that another
// graph h does not when P_g(p) is a subset of P_h(p) for every p and T_h(t) is a subset of
// T_g(t) for every t: whenever g removes a value, so does h. The original graph is the
// exception in two ways. Its degrees leave out loops, so its pattern rows are compared
// without p itself. And its rows have no loops while this runs, but the searcher and the
// NDS read them with the loops put back, so a target loop at t needs t in T_g(t). Then g is
// dropped if:
//   - every pattern row is empty: it constrains nothing;
//   - every pattern row is empty but for the diagonal, and the original graph's degrees
//     already remove everything that leaves: such a g gives no adjacency constraint (that
//     needs p != q), and its degree and NDS checks can only remove p at t when p is in
//     P_g(p) (a pattern degree of one, and an NDS of one entry, which is one) and either
//     T_g(t) is empty or every u in it has an empty T_g(u). If every such p has a larger
//     original degree than every such t, the original graph's degree check, which is made
//     wherever g's is, removes all of those first;
//   - with injectivity, every target row is full, diagonal included: its constraints all
//     hold already, and every target degree is the target's size, which no pattern degree
//     exceeds unless the pattern is bigger than the target, when there is nothing to find;
//   - some h dominates it, as above, that is kept, or comes later and is not equal to g
//     (otherwise of two equal graphs, both would go). A later h may itself be dropped, but
//     only when the graphs that are kept remove whatever h would, and g removes no more
//     than h. (If h is dominated in turn, whatever dominates h dominates g.)
// Dropping g empties its pattern side, so it gives no adjacency constraint, no degree or NDS
// filtering, and no adjacency for dom/wdeg's failure weights to count. Its target side stays,
// since the proofs of other graphs can read it. The second case is the one that drops the
// higher exact-path graphs on most instances, and for those the pattern alone says which, so
// exact_path_graphs_needed sees to it that they are never allocated at all.
auto HomomorphismModel::_drop_useless_supplementals() -> void
{
    auto & graphs = _imp->graphs;
    auto p_row = [&](unsigned g, unsigned p) -> const SVOBitset & { return graphs.pattern_graph_rows[p * max_graphs + g]; };
    auto t_row = [&](unsigned g, unsigned t) -> const SVOBitset & { return graphs.target_graph_rows[t * max_graphs + g]; };

    // every P_g(p) a subset of P_h(p) (for h = 0, whose rows are loop-stripped here, that
    // leaves out p itself)
    auto pattern_side_within = [&](unsigned g, unsigned h) {
        for (unsigned p = 0; p < pattern_size; ++p)
            if (! is_subset(p_row(g, p), p_row(h, p)))
                return false;
        return true;
    };
    // every T_h(t) a subset of T_g(t), with h = 0's loops put back
    auto target_side_within = [&](unsigned h, unsigned g) {
        for (unsigned t = 0; t < target_size; ++t)
            if (! is_subset(t_row(h, t), t_row(g, t)) || (0 == h && graphs.target_loops[t] && ! t_row(g, t).test(t)))
                return false;
        return true;
    };
    auto dominates = [&](unsigned h, unsigned g) { return pattern_side_within(g, h) && target_side_within(h, g); };

    bool injective = _imp->params.injectivity == Injectivity::Injective;
    vector<bool> kept(max_graphs, true);
    for (unsigned g = 1; g < max_graphs; ++g) {
        bool drop = _pattern_side_is_empty(g);

        if (! drop) {
            bool only_diagonal = true;
            int smallest_diagonal_degree = std::numeric_limits<int>::max();
            for (unsigned p = 0; only_diagonal && p < pattern_size; ++p) {
                if (p_row(g, p).test(p)) {
                    only_diagonal = 1 == p_row(g, p).count();
                    smallest_diagonal_degree = std::min(smallest_diagonal_degree, graphs.patterns_degrees.at(0).at(p));
                }
                else
                    only_diagonal = ! p_row(g, p).any();
            }
            if (only_diagonal) {
                drop = true;
                for (unsigned t = 0; drop && t < target_size; ++t) {
                    bool removable = true;
                    for (auto u : t_row(g, t))
                        if (t_row(g, u).any()) {
                            removable = false;
                            break;
                        }
                    if (removable && graphs.targets_degrees.at(0).at(t) >= smallest_diagonal_degree)
                        drop = false;
                }
            }
        }

        if (! drop && injective) {
            drop = true;
            for (unsigned t = 0; drop && t < target_size; ++t)
                drop = t_row(g, t).count() == target_size;
        }

        for (unsigned h = 0; ! drop && h < max_graphs; ++h) {
            if (h == g || (h < g && ! kept[h]) || ! dominates(h, g))
                continue;
            // a later h that g also dominates is equal to it, and g, the earlier, stays
            if (h > g && dominates(g, h))
                continue;
            drop = true;
        }

        if (drop) {
            kept[g] = false;
            _drop_supplemental(g);
        }
    }
}

auto HomomorphismModel::pattern_adjacency_bits(int p, int q) const -> PatternAdjacencyBitsType
{
    return _imp->graphs.pattern_adjacencies_bits[pattern_size * p + q];
}

auto HomomorphismModel::pattern_graph_row(int g, int p) const -> const SVOBitset &
{
    return _imp->graphs.pattern_graph_rows[p * max_graphs + g];
}

auto HomomorphismModel::pattern_in_neighbour_row(int p) const -> const SVOBitset &
{
    return _imp->graphs.directed ? _imp->graphs.pattern_in_neighbour_rows[p]
                                 : _imp->graphs.pattern_graph_rows[p * max_graphs + 0];
}

auto HomomorphismModel::target_graph_row(int g, int t) const -> const SVOBitset &
{
    return _imp->graphs.target_graph_rows[t * max_graphs + g];
}

auto HomomorphismModel::forward_target_graph_row(int t) const -> const SVOBitset &
{
    return _imp->graphs.forward_target_graph_rows[t];
}

auto HomomorphismModel::reverse_target_graph_row(int t) const -> const SVOBitset &
{
    return _imp->graphs.reverse_target_graph_rows[t];
}

auto HomomorphismModel::pattern_degree(int g, int p) const -> unsigned
{
    return _imp->graphs.patterns_degrees[g][p];
}

auto HomomorphismModel::target_degree(int g, int t) const -> unsigned
{
    return _imp->graphs.targets_degrees[g][t];
}

auto HomomorphismModel::largest_target_degree() const -> unsigned
{
    return _imp->graphs.largest_target_degree;
}

auto HomomorphismModel::has_vertex_labels() const -> bool
{
    return ! _imp->graphs.pattern_vertex_labels.empty();
}

auto HomomorphismModel::has_edge_labels() const -> bool
{
    return ! _imp->graphs.pattern_edge_labels.empty();
}

auto HomomorphismModel::pattern_vertex_label(int p) const -> int
{
    return _imp->graphs.pattern_vertex_labels[p];
}

auto HomomorphismModel::target_vertex_label(int t) const -> int
{
    return _imp->graphs.target_vertex_labels[t];
}

auto HomomorphismModel::pattern_edge_label(int p, int q) const -> int
{
    return _imp->graphs.pattern_edge_labels[p * pattern_size + q];
}

auto HomomorphismModel::target_edge_label(int t, int u) const -> int
{
    return _imp->graphs.target_edge_labels[t * target_size + u];
}

auto HomomorphismModel::pattern_has_loop(int p) const -> bool
{
    return _imp->graphs.pattern_loops[p];
}

auto HomomorphismModel::target_has_loop(int t) const -> bool
{
    return _imp->graphs.target_loops[t];
}

auto HomomorphismModel::pattern_related_row(int p) const -> SVOBitset
{
    auto result = pattern_graph_row(0, p);
    result |= pattern_in_neighbour_row(p);
    if (_imp->has_less_thans)
        result |= _imp->pattern_less_than_partners[p];
    return result;
}

auto HomomorphismModel::has_less_thans() const -> bool
{
    return _imp->has_less_thans;
}

auto HomomorphismModel::has_occur_less_thans() const -> bool
{
    return _imp->has_occur_less_thans;
}

auto HomomorphismModel::directed() const -> bool
{
    return _imp->graphs.directed;
}

auto HomomorphismModel::add_extra_stats(list<string> & x) const -> void
{
    auto join = [](string_view t, auto & l) -> string {
        stringstream s;
        s << t;
        for (auto & i : l)
            s << " " << i;
        return s.str();
    };

    if (! _imp->clique_data.pattern_cliques_sizes.empty()) {
        x.emplace_back(join("pattern_cliques_build_times =", _imp->clique_data.pattern_cliques_build_times));
        x.emplace_back(join("pattern_cliques_solve_times =", _imp->clique_data.pattern_cliques_solve_times));
        x.emplace_back(join("pattern_cliques_solve_find_nodes =", _imp->clique_data.pattern_cliques_solve_find_nodes));
        x.emplace_back(join("pattern_cliques_solve_prove_nodes =", _imp->clique_data.pattern_cliques_solve_prove_nodes));

        x.emplace_back(join("target_cliques_build_times =", _imp->clique_data.target_cliques_build_times));
        x.emplace_back(join("target_cliques_solve_times =", _imp->clique_data.target_cliques_solve_times));
        x.emplace_back(join("target_cliques_solve_find_nodes =", _imp->clique_data.target_cliques_solve_find_nodes));
        x.emplace_back(join("target_cliques_solve_prove_nodes =", _imp->clique_data.target_cliques_solve_prove_nodes));
    }

    x.emplace_back(join("supplemental_graph_names =", _imp->graphs.supplemental_graph_names));
    // in plan order: the exact-path graphs come first, so the unallocated ones follow
    // whichever of the allocated ones were dropped
    vector<string> dropped;
    for (auto & [g, name] : _imp->dropped_supplemental_graph_names)
        if (g <= _imp->exact_path_graphs)
            dropped.push_back(name);
    dropped.insert(dropped.end(), _imp->unallocated_exact_path_graph_names.begin(), _imp->unallocated_exact_path_graph_names.end());
    for (auto & [g, name] : _imp->dropped_supplemental_graph_names)
        if (g > _imp->exact_path_graphs)
            dropped.push_back(name);
    x.emplace_back(join("supplemental_graphs_dropped =", dropped));

    if (_imp->params.record_filter_activations)
        _imp->filter_activations.add_initial_stats(x);
}
