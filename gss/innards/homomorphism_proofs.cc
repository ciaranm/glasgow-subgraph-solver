#include <gss/clique.hh>
#include <gss/innards/graph_traits.hh>
#include <gss/innards/homomorphism_proofs.hh>

#include <algorithm>
#include <array>
#include <chrono>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

using namespace gss;
using namespace gss::innards;

using std::make_optional;
using std::make_shared;
using std::make_unique;
using std::map;
using std::move;
using std::nullopt;
using std::optional;
using std::pair;
using std::set;
using std::shared_ptr;
using std::string;
using std::vector;

using std::chrono::steady_clock;

HomomorphismProofs::HomomorphismProofs(const shared_ptr<Proof> & proof, const InputGraph & pattern, const InputGraph & target) :
    _proof(proof)
{
    for (int v = 0; v < pattern.size(); ++v)
        _pattern_names.push_back(string{pattern.vertex_name(v)});
    for (int v = 0; v < target.size(); ++v)
        _target_names.push_back(string{target.vertex_name(v)});
}

auto HomomorphismProofs::pattern_vertex(int v) const -> NamedVertex
{
    if (v < 0 || unsigned(v) >= _pattern_names.size())
        throw ProofError{"Oops, there's a bug: v out of range in pattern"};
    return pair{v, _pattern_names[v]};
}

auto HomomorphismProofs::target_vertex(int v) const -> NamedVertex
{
    if (v < 0 || unsigned(v) >= _target_names.size())
        throw ProofError{"Oops, there's a bug: v out of range in target"};
    return pair{v, _target_names[v]};
}

auto HomomorphismProofs::register_supplemental(const std::tuple<long, long, long, long> & key, int p, int t,
    std::function<void()> emit) -> void
{
    if (_pending_supplementals.contains(key) || _adjacency.labels.contains(key))
        return;
    _pending_supplementals.emplace(key, move(emit));
    _pending_by_antecedent[pair<int, int>{p, t}].push_back(key);
}

auto HomomorphismProofs::materialise_one(const std::tuple<long, long, long, long> & key) -> bool
{
    auto it = _pending_supplementals.find(key);
    if (it == _pending_supplementals.end())
        return false;
    auto emit = move(it->second);
    _pending_supplementals.erase(it);
    emit();
    return true;
}

auto HomomorphismProofs::materialise_adjacency_for(int p, int t) -> void
{
    auto it = _pending_by_antecedent.find(pair<int, int>{p, t});
    if (it == _pending_by_antecedent.end())
        return;
    auto keys = move(it->second);
    _pending_by_antecedent.erase(it);
    // each emit leaves the proof at level 0 (where the @label persists); restore the
    // search's active level once for the whole batch rather than once per supplemental.
    bool emitted_any = false;
    for (auto & key : keys)
        emitted_any = materialise_one(key) || emitted_any;
    if (emitted_any && _proof->active_level() != 0)
        _proof->emit_proof_directive("setlvl " + std::to_string(_proof->active_level()) + ";");
}

auto HomomorphismProofs::materialise_adjacency_between(int p, int q, int t) -> void
{
    // only one is kept for each head, unless elision is off, or there are extra shapes
    vector<std::tuple<long, long, long, long>> keys;
    if (auto it = _pending_by_antecedent.find(pair<int, int>{p, t}); it != _pending_by_antecedent.end())
        for (auto & key : it->second)
            if (std::get<2>(key) == q && _pending_supplementals.contains(key))
                keys.push_back(key);
    bool emitted_any = false;
    for (auto & key : keys)
        emitted_any = materialise_one(key) || emitted_any;
    if (emitted_any && _proof->active_level() != 0)
        _proof->emit_proof_directive("setlvl " + std::to_string(_proof->active_level()) + ";");
}

auto HomomorphismProofs::enough_neighbours(int g, int p, const std::vector<int> & n_p, int t, const std::vector<int> & n_t) const -> std::vector<int>
{
    if (n_p.size() <= n_t.size() + 1)
        return n_p;

    vector<int> present, pending;
    for (auto & q : n_p) {
        auto kept = _kept_supplemental_slot.find(pair{p, q});
        auto slot = (0 == g || kept == _kept_supplemental_slot.end()) ? g : int(kept->second);
        std::tuple<long, long, long, long> key{slot, p, q, t};
        if (_adjacency.labels.contains(key))
            present.push_back(q);
        else if (_pending_supplementals.contains(key))
            pending.push_back(q);
    }

    // if some have no constraint at all, leave it as it was
    if (present.size() + pending.size() < n_t.size() + 1)
        return n_p;
    present.insert(present.end(), pending.begin(), pending.end());
    present.resize(n_t.size() + 1);
    return present;
}

auto HomomorphismProofs::has_pending_supplementals() const -> bool
{
    return ! _pending_supplementals.empty();
}

auto HomomorphismProofs::create_locally_injective_constraints(const InputGraph & pattern, const InputGraph & target) -> void
{
    _locally_injective = true;

    for (int v = 0; v < pattern.size(); ++v) {
        // the neighbourhood of v: if v has a self-loop then v is its own neighbour, so
        // local injectivity also forces phi(v) to differ from its neighbours' images.
        std::vector<int> neighbours;
        for (int u = 0; u < pattern.size(); ++u)
            if (pattern.adjacent(v, u))
                neighbours.push_back(u);

        // at most one neighbour maps to a given target only bites for |N(v)| >= 2
        if (neighbours.size() < 2)
            continue;

        for (int t = 0; t < target.size(); ++t) {
            _proof->emit_model_comment("* local injectivity on neighbourhood of " + std::to_string(v) + " for value " + std::to_string(t));
            auto label = "@linj" + _pattern_names[v] + "_" + _target_names[t];
            std::string line = label;
            for (auto & u : neighbours)
                line += " -1 x" + _proof->variable_name(u, t);
            line += " >= -1 ;";
            _proof->emit_model_constraint(line);
            _locally_injective_constraints.emplace(std::pair{v, t}, label);
        }
    }
}

auto HomomorphismProofs::is_locally_injective() const -> bool
{
    return _locally_injective;
}

auto HomomorphismProofs::locally_injective_label(int p, int t) const -> const std::string &
{
    return _locally_injective_constraints.at(std::pair{p, t});
}

auto HomomorphismProofs::failure_due_to_pattern_bigger_than_target() -> void
{
    _proof->emit_proof_directive("% failure due to the pattern being bigger than the target");

    // we get a hall violator by adding up all of the things
    std::string pol = "pol";
    bool first = true;
    for (auto & [_, label] : _proof->at_least_one_value_labels()) {
        if (first) {
            pol += " " + label;
            first = false;
        }
        else
            pol += " " + label + " +";
    }

    for (auto & [_, label] : _proof->injectivity_labels())
        pol += " " + label + " +";
    pol += " ;";
    _proof->emit_proof_line(pol);
}

auto HomomorphismProofs::guessing(int depth, int p, int t) -> void
{
    _proof->emit_proof_directive("% [" + std::to_string(depth) + "] guessing " + _pattern_names[p] + "=" + _target_names[t]);
}

auto HomomorphismProofs::unit_propagating(int p, int t) -> void
{
    _proof->emit_proof_directive("% unit propagating " + _pattern_names[p] + "=" + _target_names[t]);
}

auto HomomorphismProofs::propagation_failure(const std::vector<std::pair<int, int>> & decisions, int p, int t) -> void
{
    _proof->emit_proof_directive("% [" + std::to_string(decisions.size()) + "] propagation failure on " +
        _pattern_names[p] + "=" + _target_names[t]);
    std::string line = "rup ";
    for (auto & [var, val] : decisions)
        line += " 1 ~x" + _proof->variable_name(var, val);
    line += _proof->assumption_suffix() + " >= 1 ;";
    _proof->emit_proof_line(line);
}

auto HomomorphismProofs::propagated(int p, int t, int g, int n_values, int q) -> void
{
    _proof->emit_proof_directive("% adjacency propagation from " + _pattern_names[p] + " -> " + _target_names[t] +
        " in graph pairs " + std::to_string(g) + " deleted " + std::to_string(n_values) + " values from " + _pattern_names[q]);
}

auto HomomorphismProofs::show_domains(const std::string & where, const std::vector<std::pair<int, std::vector<int>>> & domains) -> void
{
    _proof->emit_proof_directive("% " + where + ", domains follow");
    for (auto & [p, ts] : domains) {
        std::string line = "%    " + _pattern_names[p] + " size " + std::to_string(ts.size()) + " = {";
        for (auto & t : ts)
            line += " " + _target_names[t];
        line += " }";
        _proof->emit_proof_directive(line);
    }
}

auto HomomorphismProofs::initial_domain_is_empty(int p, const std::string & where) -> void
{
    _proof->emit_proof_directive("% failure due to domain " + std::to_string(p) + " being empty at " + where);
}

auto HomomorphismProofs::emit_hall_set_or_violator(const std::vector<int> & lhs, const std::vector<int> & rhs) -> void
{
    std::string comment = "% hall set or violator {";
    for (auto & l : lhs)
        comment += " " + _pattern_names[l];
    comment += " } / {";
    for (auto & r : rhs)
        comment += " " + _target_names[r];
    comment += " }";
    _proof->emit_proof_directive(comment);

    std::string pol = "pol";
    bool first = true;
    for (auto & l : lhs) {
        if (first) {
            first = false;
            pol += " " + _proof->at_least_one_value_label(l);
        }
        else
            pol += " " + _proof->at_least_one_value_label(l) + " +";
    }
    for (auto & r : rhs)
        pol += " " + _proof->injectivity_label(r) + " +";
    pol += " ;";
    _proof->emit_proof_line(pol);
}

auto HomomorphismProofs::need_elimination(int p, int t) -> void
{
    if (! _eliminations.contains(std::pair{p, t})) {
        _proof->emit_proof_directive("setlvl 0;");
        _eliminations[std::pair{p, t}] = _proof->emit_proof_line("rup 1 ~x" + _proof->variable_name(p, t) + " >= 1 ;");
        _proof->emit_proof_directive("setlvl " + std::to_string(_proof->active_level()) + ";");
    }
}

auto HomomorphismProofs::incompatible_by_loops(int p, int t) -> void
{
    // may be requested both up front (so the unit is available to later derivations and
    // search propagations) and again during domain initialisation: only emit it once.
    if (_eliminations.contains(std::pair{p, t}))
        return;
    _proof->emit_proof_directive("% cannot map " + _pattern_names[p] + " to " + _target_names[t] + " due to loop");
    _eliminations.emplace(std::pair{p, t}, _proof->emit_proof_line("rup 1 ~x" + _proof->variable_name(p, t) + " >= 1 ;"));
}

auto HomomorphismProofs::incompatible_by_non_degrees(int p, const std::vector<int> & co_p, int t, const std::vector<int> & co_t) -> void
{
    _proof->emit_proof_directive("% cannot map " + _pattern_names[p] + " to " + _target_names[t] +
        " due to non-degrees in graph pairs 0");

    // if p maps to t, each non-neighbour of p maps to a non-neighbour of t, by the induced
    // non-adjacency rows, and they are distinct, by injectivity. If t has no loop it is one
    // of those values, and p takes it, which injectivity on t also accounts for.
    std::string pol = "pol";
    bool first = true;
    for (auto & q : co_p) {
        pol += " " + _adjacency.labels.at(std::tuple<long, long, long, long>{0, p, q, t});
        if (! first)
            pol += " +";
        first = false;
    }
    for (auto & u : co_t)
        pol += " " + _proof->injectivity_label(u) + " +";
    pol += " s ;";
    auto sum_line = _proof->emit_proof_line(pol);

    _proof->emit_proof_line("ia 1 ~x" + _proof->variable_name(p, t) + " >= 1 : " + std::to_string(sum_line) + " ;");
    auto ia_line = _proof->current_proof_line();
    _eliminations.emplace(std::pair{p, t}, ia_line);

    _proof->emit_proof_directive("del id " + std::to_string(ia_line - 1) + " ;");
}

auto HomomorphismProofs::surjectivity_label(int z, int restore_level) -> const std::string &
{
    if (auto it = _surjectivity_labels.find(z); it != _surjectivity_labels.end())
        return it->second;

    // every pattern vertex has a value, and no value other than z has two pattern vertices,
    // so with equal sizes z has at least one
    std::string pol = "pol";
    for (unsigned b = 0; b < _pattern_names.size(); ++b) {
        pol += " " + _proof->at_least_one_value_label(int(b));
        if (b != 0)
            pol += " +";
    }
    for (unsigned w = 0; w < _target_names.size(); ++w)
        if (int(w) != z)
            pol += " " + _proof->injectivity_label(int(w)) + " +";
    pol += " ;";

    std::string label = "@sur" + _target_names[z];
    _proof->emit_proof_directive("setlvl 0;");
    _proof->emit_proof_line(label + " " + pol);
    _proof->emit_proof_directive("setlvl " + std::to_string(restore_level) + ";");
    return _surjectivity_labels.emplace(z, label).first->second;
}

auto HomomorphismProofs::reverse_adjacency_label(const ProcessedGraphsData & graphs, unsigned max_graphs, int p, int t, int z,
    int restore_level) -> const std::string &
{
    auto key = std::tuple{p, t, z};
    if (auto it = _reverse_adjacency_labels.find(key); it != _reverse_adjacency_labels.end())
        return it->second;

    if (z == t || ! graphs.target_graph_rows[t * max_graphs + 0].test(z))
        throw ProofError{"Oops, there's a bug: reverse adjacency for a non-edge"};

    // If p is at t, it is nowhere else, so not at z. Every other non-neighbour b of p is at a
    // non-neighbour of z, by the induced non-adjacency row for b and p (from b's side), so not
    // at z either. So by surjectivity, z's preimage is a neighbour of p. Unit propagation.
    surjectivity_label(z, restore_level);
    std::string line = "rup 1 ~x" + _proof->variable_name(p, t);
    for (auto b : graphs.pattern_graph_rows[p * max_graphs + 0])
        if (int(b) != p)
            line += " 1 x" + _proof->variable_name(int(b), z);
    line += " >= 1 ;";

    std::string label = "@rev" + _pattern_names[p] + "_" + _target_names[t] + "_" + _target_names[z];
    _proof->emit_proof_directive("setlvl 0;");
    _proof->emit_proof_line(label + " " + line);
    _proof->emit_proof_directive("setlvl " + std::to_string(restore_level) + ";");
    return _reverse_adjacency_labels.emplace(key, label).first->second;
}

auto HomomorphismProofs::reverse_supplemental(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned g, int p, int t, int u,
    int scratch) -> std::string
{
    if (0 == g)
        return reverse_adjacency_label(graphs, max_graphs, p, t, u, scratch);

    // the neighbours of a vertex other than itself, which is what the supplemental graphs
    // were built from (they are built before the loops go back into the rows)
    auto pattern_neighbours = [&](int v) {
        std::vector<int> result;
        for (auto w : graphs.pattern_graph_rows[v * max_graphs + 0])
            if (int(w) != v)
                result.push_back(int(w));
        return result;
    };
    auto rev = [&](int a, int b, int c) -> std::string { return reverse_adjacency_label(graphs, max_graphs, a, b, c, scratch); };
    auto x = [&](int a, int b) -> const std::string & { return _proof->variable_name(a, b); };
    auto ia_onto = [&](const std::set<int> & qs, long from) {
        std::string line = "ia 1 ~x" + x(p, t);
        for (auto & q : qs)
            line += " 1 x" + x(q, u);
        return _proof->emit_proof_line(line + " >= 1 : " + std::to_string(from) + " ;");
    };
    // u's preimage is not p, since p is at t
    auto without_p = [&](std::set<int> & qs, long cur) -> long {
        if (! qs.erase(p))
            return cur;
        _proof->emit_proof_line("pol " + std::to_string(cur) + " " + _proof->at_most_one_value_label(p) + " + s ;");
        return ia_onto(qs, _proof->current_proof_line());
    };

    std::set<int> wanted;
    for (auto q : graphs.pattern_graph_rows[p * max_graphs + g])
        if (int(q) != p)
            wanted.insert(int(q));

    auto paths = _reverse_slots.at(g);
    long cur;
    if (0 == paths) {
        // distance 3: follow a shortest path from t to u, one reverse adjacency row per pattern
        // vertex the preimage might be at so far, as the forward derivation does
        std::vector<int> parent(_target_names.size(), -1);
        std::vector<int> frontier{t};
        parent[t] = t;
        for (int depth = 0; depth < 3 && parent[u] == -1; ++depth) {
            std::vector<int> next;
            for (auto v : frontier)
                for (auto w : graphs.target_graph_rows[v * max_graphs + 0])
                    if (parent[w] == -1) {
                        parent[w] = v;
                        next.push_back(int(w));
                    }
            frontier = std::move(next);
        }
        if (parent[u] == -1)
            throw ProofError{"Oops, there's a bug: no path of length at most three"};
        std::vector<int> path;
        for (int v = u; v != t; v = parent[v])
            path.push_back(v);
        std::reverse(path.begin(), path.end());

        auto n_p = pattern_neighbours(p);
        std::set<int> at(n_p.begin(), n_p.end());
        std::string cur_ref = rev(p, t, path[0]);
        cur = 0;
        for (unsigned k = 1; k < path.size(); ++k) {
            std::string pol = "pol " + cur_ref;
            for (auto & c : at)
                pol += " " + rev(c, path[k - 1], path[k]) + " +";
            _proof->emit_proof_line(pol + " s ;");
            std::set<int> next;
            for (auto & c : at)
                for (auto w : pattern_neighbours(c))
                    next.insert(w);
            at = std::move(next);
            std::string line = "ia 1 ~x" + x(p, t);
            for (auto & q : at)
                line += " 1 x" + x(q, path[k]);
            cur = _proof->emit_proof_line(line + " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;");
            cur_ref = std::to_string(cur);
        }
        if (path.size() == 1) {
            // u is a neighbour of t, and the reverse adjacency row says it all
            std::string line = "ia 1 ~x" + x(p, t);
            for (auto & q : wanted)
                line += " 1 x" + x(q, u);
            return std::to_string(_proof->emit_proof_line(line + " >= 1 : " + cur_ref + " ;"));
        }
        cur = without_p(at, cur);
    }
    else {
        // exact paths: the first `paths` common neighbours of t and u have preimages that are
        // neighbours of p, and u's preimage is a neighbour of each of those, so it is two away
        // from p. Mirrors emit_exact_path_graph, with reverse adjacency rows in place of the
        // adjacency rows and the roles of injectivity and at-most-one-value swapped.
        std::vector<int> zs;
        for (auto z : graphs.target_graph_rows[t * max_graphs + 0])
            if (int(z) != t && int(z) != u && graphs.target_graph_rows[u * max_graphs + 0].test(z) && zs.size() < paths)
                zs.push_back(int(z));
        if (zs.size() < paths)
            throw ProofError{"Oops, there's a bug: too few common neighbours for a reverse supplemental"};

        auto n_p = pattern_neighbours(p);
        std::string pol = "pol";
        bool first = true;
        for (auto & z : zs) {
            pol += " " + rev(p, t, z);
            if (! first)
                pol += " +";
            first = false;
        }
        for (auto & z : zs)
            for (auto & b : n_p)
                pol += " " + rev(b, z, u) + " +";
        _proof->emit_proof_line(pol + " s ;");

        std::set<int> two_away;
        for (auto & b : n_p)
            for (auto q : pattern_neighbours(b))
                two_away.insert(q);
        cur = without_p(two_away, ia_onto(two_away, _proof->current_proof_line()));

        // and cancel anything two away from p by too few paths: its common neighbours with p
        // would need to be the preimages of all of the z's
        std::vector<long> to_add{cur};
        for (auto & q : two_away) {
            if (wanted.contains(q))
                continue;
            std::string pol2 = "pol";
            bool first2 = true;
            for (auto & z : zs) {
                pol2 += " " + rev(p, t, z);
                if (! first2)
                    pol2 += " +";
                first2 = false;
                pol2 += " " + rev(q, u, z) + " + " + _proof->injectivity_label(z) + " +";
            }
            for (auto b : graphs.pattern_graph_rows[p * max_graphs + 0])
                if (int(b) != p && int(b) != q && graphs.pattern_graph_rows[q * max_graphs + 0].test(b))
                    pol2 += " " + _proof->at_most_one_value_label(int(b)) + " +";
            _proof->emit_proof_line(pol2 + " s ;");
            to_add.push_back(_proof->emit_proof_line("ia 1 ~x" + x(p, t) + " 1 ~x" + x(q, u) + " >= 1 : " +
                std::to_string(_proof->current_proof_line()) + " ;"));
        }
        if (to_add.size() > 1) {
            std::string pol3 = "pol";
            for (unsigned i = 0; i < to_add.size(); ++i)
                pol3 += " " + std::to_string(to_add[i]) + (i == 0 ? "" : " +");
            cur = _proof->emit_proof_line(pol3 + " s ;");
        }
    }

    return std::to_string(ia_onto(wanted, cur));
}

auto HomomorphismProofs::incompatible_by_reverse_degrees(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned g, int p, int t) -> bool
{
    if (graphs.directed || (g != 0 && ! _reverse_slots.contains(g)))
        return false;

    std::vector<int> p_row, t_row;
    for (auto q : graphs.pattern_graph_rows[p * max_graphs + g])
        if (int(q) != p)
            p_row.push_back(int(q));
    for (auto u : graphs.target_graph_rows[t * max_graphs + g])
        if (int(u) != t)
            t_row.push_back(int(u));
    // the diagonals agree, since the original graph's degrees do
    if (t_row.size() <= p_row.size())
        return false;

    _proof->emit_proof_directive("% cannot map " + _pattern_names[p] + " to " + _target_names[t] +
        " due to reverse degrees in graph pairs " + std::to_string(g));

    // if p is at t, then t's neighbours in graph g have distinct preimages among p's
    int level = _proof->active_level();
    int scratch = level + 1;
    _proof->emit_proof_directive("setlvl " + std::to_string(scratch) + ";");
    std::string pol = "pol";
    for (unsigned i = 0; i <= p_row.size(); ++i)
        pol += " " + reverse_supplemental(graphs, max_graphs, g, p, t, t_row[i], scratch) + (i == 0 ? "" : " +");
    for (auto & q : p_row)
        pol += " " + _proof->at_most_one_value_label(q) + " +";
    auto sum_line = _proof->emit_proof_line(pol + " s ;");

    _proof->emit_proof_directive("setlvl " + std::to_string(level) + ";");
    _eliminations.emplace(std::pair{p, t},
        _proof->emit_proof_line("ia 1 ~x" + _proof->variable_name(p, t) + " >= 1 : " + std::to_string(sum_line) + " ;"));
    _proof->wipe_level(scratch);
    return true;
}

auto HomomorphismProofs::incompatible_by_reverse_nds(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned g, int p, int t,
    unsigned x) -> bool
{
    if (graphs.directed || (g != 0 && ! _reverse_slots.contains(g)))
        return false;

    // the sequences as the model built them: each neighbour in graph g with its degree there
    std::vector<std::pair<int, unsigned>> p_nds, t_nds;
    for (auto w : graphs.pattern_graph_rows[p * max_graphs + g])
        p_nds.emplace_back(int(w), graphs.patterns_degrees[g][w]);
    for (auto w : graphs.target_graph_rows[t * max_graphs + g])
        t_nds.emplace_back(int(w), graphs.targets_degrees[g][w]);
    auto by_degree = [](const auto & a, const auto & b) { return a.second > b.second; };
    std::sort(p_nds.begin(), p_nds.end(), by_degree);
    std::sort(t_nds.begin(), t_nds.end(), by_degree);
    if (x >= p_nds.size() || x >= t_nds.size() || t_nds[x].second <= p_nds[x].second)
        return false;

    // t's first x + 1 neighbours all have a higher degree than p's x'th, so their preimages,
    // which are distinct and among p's neighbours, have that higher degree too (anything else
    // is already eliminated by degrees), and at most x of p's neighbours do. p and t pair up
    // with each other, and are in neither list.
    unsigned threshold = p_nds[x].second;
    std::vector<int> us, higher, lower;
    for (unsigned y = 0; y <= x; ++y)
        if (t_nds[y].first != t)
            us.push_back(t_nds[y].first);
    for (auto & [q, d] : p_nds)
        if (q != p)
            (d > threshold ? higher : lower).push_back(q);
    if (us.size() <= higher.size())
        return false;

    for (auto & u : us)
        for (auto & q : lower)
            need_elimination(q, u);

    _proof->emit_proof_directive("% cannot map " + _pattern_names[p] + " to " + _target_names[t] +
        " due to reverse nds in graph pairs " + std::to_string(g));

    int level = _proof->active_level();
    int scratch = level + 1;
    _proof->emit_proof_directive("setlvl " + std::to_string(scratch) + ";");
    std::string pol = "pol";
    for (unsigned i = 0; i < us.size(); ++i)
        pol += " " + reverse_supplemental(graphs, max_graphs, g, p, t, us[i], scratch) + (i == 0 ? "" : " +");
    for (auto & q : higher)
        pol += " " + _proof->at_most_one_value_label(q) + " +";
    for (auto & u : us)
        for (auto & q : lower)
            pol += " " + std::to_string(_eliminations.at(std::pair{q, u})) + " +";
    auto sum_line = _proof->emit_proof_line(pol + " s ;");

    _proof->emit_proof_directive("setlvl " + std::to_string(level) + ";");
    _eliminations.emplace(std::pair{p, t},
        _proof->emit_proof_line("ia 1 ~x" + _proof->variable_name(p, t) + " >= 1 : " + std::to_string(sum_line) + " ;"));
    _proof->wipe_level(scratch);
    return true;
}

auto HomomorphismProofs::incompatible_by_degrees(int g, int p, const std::vector<int> & n_p, int t, const std::vector<int> & n_t) -> void
{
    auto & adjacency = _adjacency;
    _proof->emit_proof_directive("% cannot map " + _pattern_names[p] + " to " + _target_names[t] +
        " due to degrees in graph pairs " + std::to_string(g));

    std::string pol = "pol";
    bool first = true;
    for (auto & n : n_p) {
        // due to loops or labels, it might not be possible to map n to t
        if (adjacency.labels.count(std::tuple<long, long, long, long>{g, p, n, t})) {
            if (first) {
                first = false;
                pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{g, p, n, t});
            }
            else
                pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{g, p, n, t}) + " +";
        }
    }

    // if I map p to t, I have to map the neighbours of p to distinct neighbours of t.
    // Under full injectivity that distinctness is the global injectivity on each value;
    // under local injectivity it is the neighbourhood-injectivity of p (phi|N(p) is
    // injective), which is exactly what the degree pigeonhole needs.
    for (auto & n : n_t)
        pol += " " + (is_locally_injective() ? locally_injective_label(p, n) : _proof->injectivity_label(n)) + " +";

    // A derived distance-3 row lets q stay at t (its target sets are walks of at most three
    // steps), which on an undirected pattern is harmless, since t is then in its own row
    // whenever it has a neighbour. On a directed one t need not be, and then injectivity on t
    // is what stops p's neighbours following p there.
    if (_directed && _injective && g != 0 && std::find(n_t.begin(), n_t.end(), t) == n_t.end())
        pol += " " + _proof->injectivity_label(t) + " +";

    pol += " s ;";
    auto sum_line = _proof->emit_proof_line(pol);

    _proof->emit_proof_line("ia 1 ~x" + _proof->variable_name(p, t) + " >= 1 : " + std::to_string(sum_line) + " ;");
    auto ia_line = _proof->current_proof_line();
    _eliminations.emplace(std::pair{p, t}, ia_line);

    _proof->emit_proof_directive("del id " + std::to_string(ia_line - 1) + " ;");
}

auto HomomorphismProofs::incompatible_by_cycles(int g, int p, int t, const std::vector<int> & bs, const std::vector<int> & zs) -> void
{
    _proof->emit_proof_directive("% cannot map " + _pattern_names[p] + " to " + _target_names[t] +
        " due to two-cycles in graph pairs " + std::to_string(g));

    // if p maps to t, each b maps to a neighbour of t (on a directed pattern, b is on both
    // an arc into p and an arc out of it, so its image is on both into and out of t), and
    // they are distinct: global injectivity, or the neighbourhood-injectivity of p, whose
    // out-neighbours the b's all are. One more b than there are z's is enough.
    std::string pol = "pol";
    bool first = true;
    for (unsigned i = 0; i < bs.size() && i <= zs.size(); ++i) {
        auto b = bs[i];
        pol += " " + _adjacency.labels.at(std::tuple<long, long, long, long>{0, p, b, t});
        if (! first)
            pol += " +";
        first = false;
        if (_directed)
            pol += " " + _adjacency.labels.at(std::tuple<long, long, long, long>{AdjacencyProofLines::in_edge_slot, p, b, t}) +
                " + " + _proof->at_most_one_value_label(b) + " +";
    }
    for (auto & z : zs)
        pol += " " + (is_locally_injective() ? locally_injective_label(p, z) : _proof->injectivity_label(z)) + " +";
    pol += " s ;";
    auto sum_line = _proof->emit_proof_line(pol);

    _proof->emit_proof_line("ia 1 ~x" + _proof->variable_name(p, t) + " >= 1 : " + std::to_string(sum_line) + " ;");
    auto ia_line = _proof->current_proof_line();
    _eliminations.emplace(std::pair{p, t}, ia_line);

    _proof->emit_proof_directive("del id " + std::to_string(ia_line - 1) + " ;");
}

auto HomomorphismProofs::incompatible_by_three_cycle(int g, int p, int t, int a, int b, const std::vector<int> & us) -> void
{
    _proof->emit_proof_directive("% cannot map " + _pattern_names[p] + " to " + _target_names[t] +
        " due to three-cycles in graph pairs " + std::to_string(g));

    // if p is at t and a is at u, then b is after u, by adjacency, and before t, by
    // in-adjacency, and nothing is both. Neither step needs injectivity.
    std::string dels;
    for (auto & u : us) {
        auto sum_line = _proof->emit_proof_line("pol " + _adjacency.labels.at(std::tuple<long, long, long, long>{0, a, b, u}) + " " +
            _adjacency.labels.at(std::tuple<long, long, long, long>{AdjacencyProofLines::in_edge_slot, p, b, t}) +
            " + " + _proof->at_most_one_value_label(b) + " + ;");
        _proof->emit_proof_line("ia 1 ~x" + _proof->variable_name(p, t) + " 1 ~x" + _proof->variable_name(a, u) + " >= 1 : " +
            std::to_string(sum_line) + " ;");
        dels += " " + std::to_string(sum_line) + " " + std::to_string(_proof->current_proof_line());
    }

    // and a has to go somewhere after t
    _proof->emit_proof_line("rup 1 ~x" + _proof->variable_name(p, t) + " >= 1 ;");
    _eliminations.emplace(std::pair{p, t}, _proof->current_proof_line());

    if (! dels.empty())
        _proof->emit_proof_directive("del id" + dels + " ;");
}

auto HomomorphismProofs::incompatible_by_nds(int g, int p, int t, const std::vector<int> & p_subsequence,
    const std::vector<int> & t_subsequence, const std::vector<int> & t_remaining) -> void
{
    auto & adjacency = _adjacency;
    _proof->emit_proof_directive("% cannot map " + _pattern_names[p] + " to " + _target_names[t] +
        " due to nds in graph pairs " + std::to_string(g));

    for (auto & n : p_subsequence)
        for (auto & u : t_remaining)
            need_elimination(n, u);
    for (auto & n : p_subsequence)
        need_elimination(n, t_subsequence.back());

    // summing up horizontally
    std::string pol = "pol";
    bool first = true;
    for (auto & n : p_subsequence) {
        // due to loops or labels, it might not be possible to map n to t
        if (adjacency.labels.count(std::tuple<long, long, long, long>{g, p, n, t})) {
            if (first) {
                first = false;
                pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{g, p, n, t});
            }
            else
                pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{g, p, n, t}) + " +";
        }
    }

    // injectivity in the square: each column of the square holds at most one of p's
    // neighbours. Under full injectivity that is the global injectivity on the value;
    // under local injectivity it is the neighbourhood-injectivity of p (at most one
    // neighbour of p maps to t), exactly as in the degree pigeonhole above.
    for (auto & tsub : t_subsequence) {
        if (tsub != t_subsequence.back())
            pol += " " + (is_locally_injective() ? locally_injective_label(p, tsub) : _proof->injectivity_label(tsub)) + " +";
    }

    // block to the right of the failing square
    for (auto & n : p_subsequence) {
        for (auto & u : t_remaining) {
            /* n -> u is already eliminated by degree or loop */
            pol += " " + std::to_string(_eliminations[std::pair{n, u}]) + " +";
        }
    }

    // final column
    for (auto & n : p_subsequence) {
        /* n -> t_subsequence.back() is already eliminated by degree or loop */
        pol += " " + std::to_string(_eliminations[std::pair{n, t_subsequence.back()}]) + " +";
    }

    // the column for t itself, as in the degree pigeonhole
    if (_directed && _injective && g != 0 &&
        std::find(t_subsequence.begin(), t_subsequence.end(), t) == t_subsequence.end() &&
        std::find(t_remaining.begin(), t_remaining.end(), t) == t_remaining.end())
        pol += " " + _proof->injectivity_label(t) + " +";

    pol += " s ;";
    auto sum_line = _proof->emit_proof_line(pol);

    _proof->emit_proof_line("ia 1 ~x" + _proof->variable_name(p, t) + " >= 1 : " + std::to_string(sum_line) + " ;");
    auto ia_line = _proof->current_proof_line();

    _proof->emit_proof_directive("del id " + std::to_string(ia_line - 1) + " ;");
}

auto HomomorphismProofs::emit_adjacency_constraint(int p, int q, int t, const std::vector<int> & permitted, bool in_edge) -> void
{
    std::string adj_label = std::string{in_edge ? "@inadj" : "@adj"} + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : permitted)
        line += " 1 x" + _proof->variable_name(q, u);
    line += " >= 1 ;";
    _proof->emit_model_constraint(line);
    long slot = in_edge ? AdjacencyProofLines::in_edge_slot : 0;
    _model_adjacency_labels.push_back(ModelAdjacencyRow{p, t, q, slot, adj_label});

    auto & adjacency = _adjacency;
    adjacency.labels.emplace(std::tuple<long, long, long, long>{slot, p, q, t}, adj_label);
    adjacency.permitted.emplace(std::tuple<long, long, long, long>{slot, p, q, t},
        std::vector<long>(permitted.begin(), permitted.end()));
}

auto HomomorphismProofs::emit_exact_path_graph(int g, int p, int q, const std::vector<int> & between_p_and_q,
    int t, const std::vector<int> & n_t, const std::vector<std::pair<int, std::vector<int>>> & two_away_from_t,
    const std::vector<int> & d_n_t, bool transposed) -> void
{
    auto & adjacency = _adjacency;

    // On an undirected pattern, between_p_and_q are common neighbours of p and q, and both
    // hops below follow edges, as does the cross step that cancels a vertex u with too few
    // walks to it (q at u forces each b next to u). On a directed one they are the middle
    // vertices of walks q -> b -> p, and n_t and two_away_from_t are about walks into t, so
    // both hops go backwards along an arc, through the in-edge rows, and the cross step
    // follows q -> b forwards. A transposed row is the other way round: the walks are
    // p -> b -> q, the hops go forwards, and the cross step backwards along b -> q. Either
    // way, on a directed pattern the b's are all out-neighbours of the walks' first vertex.
    const long in_edge = AdjacencyProofLines::in_edge_slot;
    const long hop = (_directed && ! transposed) ? in_edge : 0;
    const long cross = (_directed && transposed) ? in_edge : 0;
    const int walks_start = _directed ? (transposed ? p : q) : p;

    // Whether "q does not map to t" follows from p mapping to t. Under full injectivity it
    // always does. Under local injectivity it needs a vertex with both p and q among its
    // out-neighbours: on an undirected pattern any b does, but on a directed one the walks
    // give none. Then t stays in the constraint when it is a neighbour of itself in this
    // graph (enough walks t -> b -> t), and is otherwise cancelled like any other vertex two
    // away from t with too few walks in between.
    const bool cancel_t = ! (is_locally_injective() && _directed);
    const long record_slot = transposed ? AdjacencyProofLines::transposed(g) : g;

    // tidy up to get what we wanted. do this first so we can check for duplicates
    std::string tidied_up = "1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d_n_t)
        if (u != t || ! cancel_t)
            tidied_up += " 1 x" + _proof->variable_name(q, u);
    tidied_up += " >= 1 :";

    if (auto cached = _proof->cached_proof_line(tidied_up)) {
        adjacency.labels.emplace(std::tuple<long, long, long, long>{record_slot, p, q, t}, *cached);
        return;
    }

    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] +
        " in " + (transposed ? "transposed " : "") + "G^[" + std::to_string(g) + "x2] so " + _pattern_names[q] + " maps to one of...");

    // Scratch one level above the search: wiplvl wipes every level >= its argument (that is
    // how forget_level discards a search subtree), so a hardcoded level 1 would wipe the whole
    // search trail when materialising mid-search. The @label is emitted at level 0 below so it
    // persists; the caller restores the search level.
    int scratch = _proof->active_level() + 1;
    _proof->emit_proof_directive("setlvl " + std::to_string(scratch) + ";");

    // if p maps to t then things in between_p_and_q have to go to one of these, and then go
    // two hops out cancelling between_p_and_q things with where q can go
    std::string pol = "pol";
    bool first = true;
    for (auto & b : between_p_and_q) {
        pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{hop, p, b, t});
        if (! first)
            pol += " s +";
        first = false;
    }
    for (auto & b : between_p_and_q)
        for (auto & w : n_t)
            // due to loops or labels, it might not be possible to map to w
            if (adjacency.labels.contains(std::tuple<long, long, long, long>{hop, b, q, w}))
                pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{hop, b, q, w}) + " +";
    pol += " s ;";
    _proof->emit_proof_line(pol);

    // first tidy-up step: if p maps to t then q maps to something a two-walk away from t. The
    // adjacency constraints summed above are the loop-cancelled forms, so plain implication
    // addition closes it.
    {
        std::string line = "ia 1 ~x" + _proof->variable_name(p, t);
        for (auto & u : two_away_from_t)
            line += " 1 x" + _proof->variable_name(q, u.first);
        line += " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
        _proof->emit_proof_line(line);
    }

    // if p maps to t then q does not map to t. Under full injectivity that is the global
    // injectivity on t; under local injectivity on an undirected pattern p and q share a
    // common neighbour b (that is what between_p_and_q holds), so the neighbourhood-
    // injectivity of b forbids them both mapping to t. Either way the constraint cancels the
    // "q maps to t" term. (See cancel_t for the directed locally injective case.)
    if (cancel_t) {
        const std::string & inj = is_locally_injective()
            ? locally_injective_label(between_p_and_q.front(), t)
            : _proof->injectivity_label(t);
        _proof->emit_proof_line("pol " + std::to_string(_proof->current_proof_line()) + " " + inj + " + s ;");

        // and cancel out stray extras from injectivity
        std::string line = "ia 1 ~x" + _proof->variable_name(p, t);
        for (auto & u : two_away_from_t)
            if (u.first != t)
                line += " 1 x" + _proof->variable_name(q, u.first);
        line += " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
        _proof->emit_proof_line(line);
    }

    std::vector<long> things_to_add_up;
    things_to_add_up.push_back(_proof->current_proof_line());

    // cancel out anything that is two away from t, but by insufficiently many paths
    for (auto & u : two_away_from_t) {
        if ((u.first == t && cancel_t) || (std::find(d_n_t.begin(), d_n_t.end(), u.first) != d_n_t.end()))
            continue;

        std::string pol2 = "pol";
        bool first2 = true;
        for (auto & b : between_p_and_q) {
            pol2 += " " + adjacency.labels.at(std::tuple<long, long, long, long>{hop, p, b, t});
            if (! first2)
                pol2 += " +";
            first2 = false;
            pol2 += " " + adjacency.labels.at(std::tuple<long, long, long, long>{cross, q, b, u.first}) + " +";
            pol2 += " " + _proof->at_most_one_value_label(b) + " +";
        }
        // the between-vertices must map to distinct common neighbours of t and u (the z's):
        // global injectivity on each z, or under local injectivity the neighbourhood-
        // injectivity of p (the between-vertices are all neighbours of p) -- the same pigeonhole.
        // On a directed pattern they are all out-neighbours of the walks' first vertex instead.
        for (auto & z : u.second)
            pol2 += " " + (is_locally_injective() ? locally_injective_label(walks_start, z) : _proof->injectivity_label(z)) + " +";
        pol2 += " s ;";
        _proof->emit_proof_line(pol2);

        // want: ~x_p_t + ~x_q_u >= 1
        std::string line = "ia 1 ~x" + _proof->variable_name(p, t) + " 1 ~x" + _proof->variable_name(q, u.first) +
            " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
        things_to_add_up.push_back(_proof->emit_proof_line(line));
    }

    // do the getting rid of
    if (things_to_add_up.size() > 1) {
        std::string pol3 = "pol";
        bool first3 = true;
        for (auto & line_id : things_to_add_up) {
            pol3 += " " + std::to_string(line_id);
            if (! first3)
                pol3 += " +";
            first3 = false;
        }
        pol3 += " s ;";
        _proof->emit_proof_line(pol3);
    }

    _proof->emit_proof_directive("setlvl 0;");
    std::string adj_label = "@g" + std::to_string(g) + (transposed ? "tadj" : "adj") + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    _proof->emit_proof_line(adj_label + " ia " + tidied_up + " " + std::to_string(_proof->current_proof_line()) + " ;");
    adjacency.labels.emplace(std::tuple<long, long, long, long>{record_slot, p, q, t}, adj_label);
    _proof->cache_proof_line(tidied_up, adj_label);
    _proof->wipe_level(scratch);
}

auto HomomorphismProofs::prove_exact_path_graphs(const ProcessedGraphsData & graphs, unsigned max_graphs,
    const std::vector<std::pair<int, unsigned>> & exact_path_index_and_slot, unsigned exact_path_1_slot,
    bool elide_subsumed) -> std::set<std::pair<int, int>>
{
    const unsigned pattern_size = _pattern_names.size();
    const unsigned target_size = _target_names.size();

    std::set<std::pair<int, int>> covered;

    for (auto & [index, slot] : exact_path_index_and_slot)
        _reverse_slots[slot] = unsigned(index);

    // What a lazy supplemental needs to know about its target vertex depends only on the
    // slot and t, not on the pattern edge, so it is built once per (slot, t) and shared by
    // every pattern edge's closure. Copying it into each closure took memory proportional to
    // pattern edges times target vertices times target neighbourhoods (200 GB on a
    // 270-vertex pattern against a 300-vertex target).
    struct TargetData
    {
        vector<int> n_t, d_n_t;
        vector<pair<int, vector<int>>> two_away_from_t;
    };
    map<pair<unsigned, unsigned>, shared_ptr<const TargetData>> target_data;
    auto target_data_for = [&](unsigned slot, unsigned t) -> shared_ptr<const TargetData> {
        auto & d = target_data[pair{slot, t}];
        if (! d) {
            auto n = make_shared<TargetData>();
            // On a directed pattern, an exact-path graph's row of t holds the vertices with
            // enough walks into t, so its derivation wants t's in-neighbours, and for each w
            // two away, the vertices on a walk w -> . -> t. The g=0 rows are loop-stripped
            // while the supplementals are built; the reverse rows are not, so drop t itself.
            auto n_t_row = graphs.target_graph_rows[t * max_graphs + 0];
            if (_directed) {
                n_t_row = graphs.reverse_target_graph_rows[t];
                n_t_row.reset(t);
            }
            const auto & nd_t = graphs.target_graph_rows[t * max_graphs + slot];
            n->n_t.assign(n_t_row.begin(), n_t_row.end());
            n->d_n_t.assign(nd_t.begin(), nd_t.end());
            for (auto w : graphs.target_graph_rows[t * max_graphs + exact_path_1_slot]) {
                auto n_t_w = graphs.target_graph_rows[w * max_graphs + 0];
                n_t_w &= n_t_row;
                n->two_away_from_t.emplace_back(int(w), vector<int>(n_t_w.begin(), n_t_w.end()));
            }
            d = move(n);
        }
        return d;
    };

    // The same for the transposed rows of a directed pattern, about walks out of t: t's
    // out-neighbours, the u with t in this graph's row of u, and for each u with t in the
    // first exact-path graph's row of u, the vertices on a walk t -> . -> u. Columns are
    // built once per slot.
    map<unsigned, vector<SVOBitset>> columns;
    auto column = [&](unsigned slot, unsigned t) -> const SVOBitset & {
        auto & c = columns[slot];
        if (c.empty()) {
            c.resize(target_size, SVOBitset{target_size, 0});
            for (unsigned u = 0; u < target_size; ++u)
                for (auto v : graphs.target_graph_rows[u * max_graphs + slot])
                    c[v].set(u);
        }
        return c[t];
    };
    map<pair<unsigned, unsigned>, shared_ptr<const TargetData>> transposed_target_data;
    auto transposed_target_data_for = [&](unsigned slot, unsigned t) -> shared_ptr<const TargetData> {
        auto & d = transposed_target_data[pair{slot, t}];
        if (! d) {
            auto n = make_shared<TargetData>();
            const auto & n_t_row = graphs.target_graph_rows[t * max_graphs + 0];
            n->n_t.assign(n_t_row.begin(), n_t_row.end());
            const auto & nd_t = column(slot, t);
            n->d_n_t.assign(nd_t.begin(), nd_t.end());
            for (auto u : column(exact_path_1_slot, t)) {
                auto n_t_u = graphs.reverse_target_graph_rows[u];
                n_t_u.reset(u);
                n_t_u &= n_t_row;
                n->two_away_from_t.emplace_back(int(u), vector<int>(n_t_u.begin(), n_t_u.end()));
            }
            d = move(n);
        }
        return d;
    };

    for (unsigned p = 0; p < pattern_size; ++p) {
        for (unsigned q = 0; q < pattern_size; ++q) {
            if (p == q)
                continue;

            // the exact-path indices (with their slot) whose pattern edge (p,q) holds.
            vector<pair<int, unsigned>> emit_for;
            for (auto & [gg, ss] : exact_path_index_and_slot)
                if (graphs.pattern_graph_rows[p * max_graphs + ss].test(q))
                    emit_for.emplace_back(gg, ss);
            if (emit_for.empty())
                continue;

            // Eliding: the highest index has the smallest target set and so subsumes every
            // lower index's constraint for this head, so emit only it and record (p,q) as
            // covered (distance3, which is wider still, then skips it). Otherwise emit them
            // all (the index list is ascending, so the last entry is the highest index).
            // On a directed pattern this graph's row of p holds the q with walks into p, while
            // the distance-3 graph's holds the q that p reaches, so neither subsumes the other.
            if (elide_subsumed) {
                if (! _directed)
                    covered.emplace(p, q);
                emit_for = {emit_for.back()};
                // remember which slot's constraint we kept, so a degree/NDS check on a lower
                // (elided) exact-path graph or on distance3 can weaken from it on demand.
                _kept_supplemental_slot[pair{int(p), int(q)}] = emit_for.front().second;
            }

            for (auto & [g, slot] : emit_for) {
                // common neighbours, or on a directed pattern the b with q -> b -> p (the
                // in-neighbour rows keep self-loops, and p is not a middle vertex)
                auto n_p_q = _directed ? graphs.pattern_in_neighbour_rows[p] : graphs.pattern_graph_rows[p * max_graphs + 0];
                n_p_q &= graphs.pattern_graph_rows[q * max_graphs + 0];
                n_p_q.reset(p);
                vector<int> between_p_and_q;
                for (auto v : n_p_q) {
                    between_p_and_q.push_back(int(v));
                    if (between_p_and_q.size() >= unsigned(g))
                        break;
                }

                auto shared_between = make_shared<const vector<int>>(move(between_p_and_q));
                for (unsigned t = 0; t < target_size; ++t) {
                    auto data = target_data_for(slot, t);
                    int slot_i = int(slot), p_i = int(p), q_i = int(q), t_i = int(t);
                    register_supplemental(std::tuple<long, long, long, long>{slot_i, p_i, q_i, t_i}, p_i, t_i,
                        [this, slot_i, p_i, q_i, t_i, shared_between, data]() {
                            emit_exact_path_graph(slot_i, p_i, q_i, *shared_between, t_i, data->n_t, data->two_away_from_t, data->d_n_t);
                        });

                    // On a directed pattern the searcher, with p at some w, takes away the
                    // values t of q with w not in this graph's row of t, and for that to unit
                    // propagate, the row has to be there the other way round too: if q maps
                    // to t, then p maps to some u with t in this graph's row of u. That is
                    // the transposed row, about q at t, over the same walks q -> b -> p.
                    if (_directed) {
                        auto tdata = transposed_target_data_for(slot, t);
                        register_supplemental(std::tuple<long, long, long, long>{AdjacencyProofLines::transposed(slot_i), q_i, p_i, t_i}, q_i, t_i,
                            [this, slot_i, p_i, q_i, t_i, shared_between, tdata]() {
                                emit_exact_path_graph(slot_i, q_i, p_i, *shared_between, t_i, tdata->n_t, tdata->two_away_from_t, tdata->d_n_t, true);
                            });
                    }
                }
            }
        }
    }

    return covered;
}

auto HomomorphismProofs::emit_distance3_graph_distance_1(int g, int p, int q, int t,
    const std::vector<int> & d3_from_t, bool transposed) -> void
{
    auto & adjacency = _adjacency;
    const long hop = transposed ? AdjacencyProofLines::in_edge_slot : 0;
    const long record_slot = transposed ? AdjacencyProofLines::transposed(g) : g;
    const std::string kind = transposed ? "@d3tadj" : "@d3adj";
    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] +
        " in G^3 so by adjacency, " + _pattern_names[q] + " maps to one of...");

    // single-line derivation: emit the @label at the top level so it persists across search
    // backtracking (the caller restores the active level for the batch).
    _proof->emit_proof_directive("setlvl 0;");
    std::string adj_label = kind + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " ia 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d3_from_t)
        line += " 1 x" + _proof->variable_name(q, u);
    line += " >= 1 : " + adjacency.labels.at(std::tuple<long, long, long, long>{hop, p, q, t}) + " ;";
    _proof->emit_proof_line(line);

    adjacency.labels.emplace(std::tuple<long, long, long, long>{record_slot, p, q, t}, adj_label);
}

auto HomomorphismProofs::emit_distance3_graph_distance_2(int g, int p, int q, int path1, int t,
    const std::vector<int> & d1_from_t, const std::vector<int> & d2_from_t,
    const std::vector<int> & d3_from_t, bool transposed) -> void
{
    auto & adjacency = _adjacency;
    const long hop = transposed ? AdjacencyProofLines::in_edge_slot : 0;
    const long record_slot = transposed ? AdjacencyProofLines::transposed(g) : g;
    const std::string kind = transposed ? "@d3tadj" : "@d3adj";
    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] +
        " in G^3 so using vertex " + _pattern_names[path1] + ", " + _pattern_names[q] + " maps to one of...");

    // scratch one level above the search (see emit_exact_path_graph).
    int scratch = _proof->active_level() + 1;
    _proof->emit_proof_directive("setlvl " + std::to_string(scratch) + ";");

    // if p maps to t then the first thing on the path from p to q has to go to one of, so the
    // second thing on the path from p to q has to go to one of...
    std::string pol = "pol " + adjacency.labels.at(std::tuple<long, long, long, long>{hop, p, path1, t});
    for (auto & u : d1_from_t)
        pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{hop, path1, q, u}) + " +";
    pol += " ;";
    _proof->emit_proof_line(pol);

    // tidy up
    std::string ia = "ia 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d2_from_t)
        ia += " 1 x" + _proof->variable_name(q, u);
    ia += " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
    _proof->emit_proof_line(ia);

    _proof->emit_proof_directive("setlvl 0;");

    std::string adj_label = kind + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " ia 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d3_from_t)
        line += " 1 x" + _proof->variable_name(q, u);
    line += " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
    _proof->emit_proof_line(line);

    adjacency.labels.emplace(std::tuple<long, long, long, long>{record_slot, p, q, t}, adj_label);
    // self-clean the scratch (lazy ordering means we can't rely on a later supplemental's
    // wiplvl); the @label is at level 0, and the caller restores the search's active level.
    _proof->wipe_level(scratch);
}

auto HomomorphismProofs::emit_distance3_graph(int g, int p, int q, int path1, int path2, int t,
    const std::vector<int> & d1_from_t, const std::vector<int> & d2_from_t,
    const std::vector<int> & d3_from_t, bool transposed) -> void
{
    auto & adjacency = _adjacency;
    const long hop = transposed ? AdjacencyProofLines::in_edge_slot : 0;
    const long record_slot = transposed ? AdjacencyProofLines::transposed(g) : g;
    const std::string kind = transposed ? "@d3tadj" : "@d3adj";
    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] +
        " in G^3 so using path " + _pattern_names[path1] + " -- " + _pattern_names[path2] + ", " +
        _pattern_names[q] + " maps to one of...");

    // scratch one level above the search (see emit_exact_path_graph).
    int scratch = _proof->active_level() + 1;
    _proof->emit_proof_directive("setlvl " + std::to_string(scratch) + ";");

    // if p maps to t then the first thing on the path from p to q has to go to one of, so the
    // second thing on the path from p to q has to go to one of...
    std::string pol = "pol " + adjacency.labels.at(std::tuple<long, long, long, long>{hop, p, path1, t});
    for (auto & u : d1_from_t)
        pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{hop, path1, path2, u}) + " +";
    pol += " ;";
    _proof->emit_proof_line(pol);

    // tidy up
    std::string ia = "ia 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d2_from_t)
        ia += " 1 x" + _proof->variable_name(path2, u);
    ia += " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
    _proof->emit_proof_line(ia);

    std::string pol2 = "pol " + std::to_string(_proof->current_proof_line());
    for (auto & u : d2_from_t)
        pol2 += " " + adjacency.labels.at(std::tuple<long, long, long, long>{hop, path2, q, u}) + " s +";
    pol2 += " ;";
    _proof->emit_proof_line(pol2);

    _proof->emit_proof_directive("setlvl 0;");

    std::string adj_label = kind + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " ia 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d3_from_t)
        line += " 1 x" + _proof->variable_name(q, u);
    line += " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
    _proof->emit_proof_line(line);

    adjacency.labels.emplace(std::tuple<long, long, long, long>{record_slot, p, q, t}, adj_label);
    // self-clean the scratch (lazy ordering means we can't rely on a later supplemental's
    // wiplvl); the @label is at level 0, and the caller restores the search's active level.
    _proof->wipe_level(scratch);
}

auto HomomorphismProofs::prove_distance3_graphs(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned slot,
    const std::set<std::pair<int, int>> & covered_by_exact_path) -> void
{
    const unsigned pattern_size = _pattern_names.size();
    const unsigned target_size = _target_names.size();

    _reverse_slots[slot] = 0;

    // the vertices within distance 1, 2 and 3 of t depend only on t, so they are built once
    // per t and shared by every pattern edge's closure (see prove_exact_path_graphs).
    struct TargetData
    {
        vector<int> d1_from_t, d2_from_t, d3_from_t;
    };
    vector<shared_ptr<const TargetData>> target_data(target_size);
    auto target_data_for = [&](unsigned t) -> shared_ptr<const TargetData> {
        if (! target_data[t]) {
            auto n = make_shared<TargetData>();
            set<int> d2_from_t_set, d3_from_t_set;
            auto n_t = graphs.target_graph_rows[t * max_graphs + 0];
            n_t.set(t);
            for (auto v : n_t) {
                n->d1_from_t.push_back(int(v));
                auto n_v = graphs.target_graph_rows[v * max_graphs + 0];
                n_v.set(v);
                for (auto w : n_v) {
                    d2_from_t_set.insert(int(w));
                    auto n_w = graphs.target_graph_rows[w * max_graphs + 0];
                    n_w.set(w);
                    for (auto x : n_w)
                        d3_from_t_set.insert(int(x));
                }
            }
            n->d2_from_t.assign(d2_from_t_set.begin(), d2_from_t_set.end());
            n->d3_from_t.assign(d3_from_t_set.begin(), d3_from_t_set.end());
            target_data[t] = move(n);
        }
        return target_data[t];
    };

    // and for the transposed rows of a directed pattern, the vertices from which t is within
    // distance 1, 2 and 3, along the reverse rows
    vector<shared_ptr<const TargetData>> transposed_target_data(target_size);
    auto transposed_target_data_for = [&](unsigned t) -> shared_ptr<const TargetData> {
        if (! transposed_target_data[t]) {
            auto n = make_shared<TargetData>();
            set<int> d2_set, d3_set;
            auto n_t = graphs.reverse_target_graph_rows[t];
            n_t.set(t);
            for (auto v : n_t) {
                n->d1_from_t.push_back(int(v));
                auto n_v = graphs.reverse_target_graph_rows[v];
                n_v.set(v);
                for (auto w : n_v) {
                    d2_set.insert(int(w));
                    auto n_w = graphs.reverse_target_graph_rows[w];
                    n_w.set(w);
                    for (auto x : n_w)
                        d3_set.insert(int(x));
                }
            }
            n->d2_from_t.assign(d2_set.begin(), d2_set.end());
            n->d3_from_t.assign(d3_set.begin(), d3_set.end());
            transposed_target_data[t] = move(n);
        }
        return transposed_target_data[t];
    };

    for (unsigned p = 0; p < pattern_size; ++p) {
        for (unsigned q = 0; q < pattern_size; ++q) {
            // only do this if they're actually adjacent
            if (p == q || ! graphs.pattern_graph_rows[p * max_graphs + slot].test(q))
                continue;

            // a distance-3 constraint's target set (within distance 3 of t) is a superset of
            // any exact-path set (within two paths of t) for the same head, so if exact-path
            // already covered (p,q) the distance-3 form is subsumed -- skip it.
            if (covered_by_exact_path.contains(pair{int(p), int(q)}))
                continue;

            // this (p,q) is not exact-path-covered, so the distance-3 graph holds its kept
            // (strongest) constraint -- record the slot for on-demand weakening if needed. On
            // a directed pattern an exact-path graph may have kept one for (p,q) too, about the
            // other direction, and the exact-path graphs weaken from that one, so leave it.
            _kept_supplemental_slot.emplace(pair{int(p), int(q)}, slot);

            bool actually_adjacent = false;
            optional<int> path_from_p_to_q_1 = nullopt, path_from_p_to_q_2 = nullopt;

            auto n_p = graphs.pattern_graph_rows[p * max_graphs + 0];

            // are they actually distance 1 apart?
            if (n_p.test(q))
                actually_adjacent = true;
            else {
                // the distance-3 graph follows arcs forwards, so on a directed pattern the
                // middle of a two-step path p -> v -> q is an in-neighbour of q (#74)
                auto n_q = _directed ? graphs.pattern_in_neighbour_rows[q] : graphs.pattern_graph_rows[q * max_graphs + 0];

                auto n_p_q = n_p;
                n_p_q &= n_q;
                n_p_q.reset(p);
                n_p_q.reset(q);

                if (n_p_q.any()) {
                    // they're actually distance 2 apart
                    path_from_p_to_q_1 = int(n_p_q.find_first());
                }
                else {
                    // find a path of length 3
                    n_p.reset(p);
                    n_p.reset(q);
                    [&]() {
                        for (auto v : n_p) {
                            auto n_v = graphs.pattern_graph_rows[v * max_graphs + 0];
                            n_v.reset(v);
                            n_v.reset(p);
                            n_v.reset(q);
                            for (auto w : n_v)
                                if (graphs.pattern_graph_rows[w * max_graphs + 0].test(q)) {
                                    path_from_p_to_q_1 = int(v);
                                    path_from_p_to_q_2 = int(w);
                                    return;
                                }
                        }
                    }();
                }

                if (! path_from_p_to_q_1)
                    throw ProofError{"Oops, there's a bug: missing path from " + _pattern_names[p] + " to " + _pattern_names[q]};
            }

            for (unsigned t = 0; t < target_size; ++t) {
                auto data = target_data_for(t);
                int slot_i = int(slot), p_i = int(p), q_i = int(q), t_i = int(t);
                bool adj = actually_adjacent;
                int path1 = path_from_p_to_q_1.value_or(-1);
                optional<int> path2 = path_from_p_to_q_2;
                register_supplemental(std::tuple<long, long, long, long>{slot_i, p_i, q_i, t_i}, p_i, t_i,
                    [this, slot_i, p_i, q_i, t_i, adj, path1, path2, data]() {
                        if (adj)
                            emit_distance3_graph_distance_1(slot_i, p_i, q_i, t_i, data->d3_from_t);
                        else if (path2)
                            emit_distance3_graph(slot_i, p_i, q_i, path1, *path2, t_i, data->d1_from_t, data->d2_from_t, data->d3_from_t);
                        else
                            emit_distance3_graph_distance_2(slot_i, p_i, q_i, path1, t_i, data->d1_from_t, data->d2_from_t, data->d3_from_t);
                    });

                // the transposed row, about q at t, along the same path backwards (see
                // prove_exact_path_graphs for why a directed pattern needs it)
                if (_directed) {
                    auto tdata = transposed_target_data_for(t);
                    register_supplemental(std::tuple<long, long, long, long>{AdjacencyProofLines::transposed(slot_i), q_i, p_i, t_i}, q_i, t_i,
                        [this, slot_i, p_i, q_i, t_i, adj, path1, path2, tdata]() {
                            if (adj)
                                emit_distance3_graph_distance_1(slot_i, q_i, p_i, t_i, tdata->d3_from_t, true);
                            else if (path2)
                                emit_distance3_graph(slot_i, q_i, p_i, *path2, path1, t_i, tdata->d1_from_t, tdata->d2_from_t, tdata->d3_from_t, true);
                            else
                                emit_distance3_graph_distance_2(slot_i, q_i, p_i, path1, t_i, tdata->d1_from_t, tdata->d2_from_t, tdata->d3_from_t, true);
                        });
                }
            }
        }
    }
}

auto HomomorphismProofs::emit_shape_graph(int g, int p, int q, int t, const std::vector<int> & n_t) -> void
{
    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] +
        " in shape graph " + std::to_string(g) + " so " + _pattern_names[q] + " maps to one of...");
    // single-line assertion: emit the @label at the top level so it persists across search
    // backtracking (the caller restores the active level for the batch).
    _proof->emit_proof_directive("setlvl 0;");
    std::string adj_label = "@g" + std::to_string(g) + "adj" + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " a 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : n_t)
        line += " 1 x" + _proof->variable_name(q, u);
    line += " >= 1 ;";
    _proof->emit_proof_line(line);

    _adjacency.labels.emplace(std::tuple<long, long, long, long>{g, p, q, t}, adj_label);
}

auto HomomorphismProofs::prove_extra_shape(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned slot) -> void
{
    const unsigned pattern_size = _pattern_names.size();
    const unsigned target_size = _target_names.size();

    // t's row in the shape graph, built once per t and shared (see prove_exact_path_graphs)
    vector<shared_ptr<const vector<int>>> target_rows(target_size);

    for (unsigned p = 0; p < pattern_size; ++p) {
        for (unsigned q = 0; q < pattern_size; ++q) {
            // only do this if they're actually adjacent
            if (! graphs.pattern_graph_rows[p * max_graphs + slot].test(q))
                continue;

            for (unsigned t = 0; t < target_size; ++t) {
                if (! target_rows[t]) {
                    const auto & n_t_row = graphs.target_graph_rows[t * max_graphs + slot];
                    target_rows[t] = make_shared<const vector<int>>(n_t_row.begin(), n_t_row.end());
                }
                auto n_t = target_rows[t];
                int slot_i = int(slot), p_i = int(p), q_i = int(q), t_i = int(t);
                register_supplemental(std::tuple<long, long, long, long>{slot_i, p_i, q_i, t_i}, p_i, t_i,
                    [this, slot_i, p_i, q_i, t_i, n_t]() {
                        emit_shape_graph(slot_i, p_i, q_i, t_i, *n_t);
                    });
            }
        }
    }
}

auto HomomorphismProofs::emit_model(const InputGraph & pattern, const InputGraph & target, const HomomorphismParams & params) -> void
{
    // set up our model file, with a set of OPB variables for each CP variable
    for (int n = 0; n < pattern.size(); ++n) {
        _proof->create_cp_variable(
            n, target.size(),
            [&](int v) { return pattern.vertex_name(v); },
            [&](int v) { return target.vertex_name(v); });
    }

    // generate constraints for injectivity
    if (params.injectivity == Injectivity::Injective) {
        _injective = true;
        _proof->create_injectivity_constraints(pattern.size(), target.size(),
            [&](int v) { return target.vertex_name(v); });
    }
    else if (params.injectivity == Injectivity::LocallyInjective)
        // local injectivity: for each pattern vertex and each target, at most one of
        // that vertex's neighbours may map there (so phi restricted to a neighbourhood
        // is injective). The neighbourhood analogue of the injectivity constraints.
        create_locally_injective_constraints(pattern, target);

    // the target's rows, once, rather than looking up every pair for every pattern edge
    vector<vector<int>> target_neighbours(target.size());
    target.for_each_edge([&](int t, int u, std::string_view) { target_neighbours[t].push_back(u); });
    for (auto & n : target_neighbours) {
        std::sort(n.begin(), n.end());
        n.erase(std::unique(n.begin(), n.end()), n.end());
    }

    // If either graph is directed, so is the model (as in HomomorphismModel), and the
    // in-neighbours are needed too, for the in-edge rows below. (for_each_edge gives each edge
    // of an undirected graph both ways, so this is right for one too.)
    _directed = pattern.directed() || target.directed();
    vector<vector<int>> target_in_neighbours;
    if (_directed) {
        target_in_neighbours.resize(target.size());
        target.for_each_edge([&](int t, int u, std::string_view) { target_in_neighbours[u].push_back(t); });
        for (auto & n : target_in_neighbours) {
            std::sort(n.begin(), n.end());
            n.erase(std::unique(n.begin(), n.end()), n.end());
        }
    }

    // generate edge constraints, and also handle loops here
    for (int p = 0; p < pattern.size(); ++p) {
        for (int t = 0; t < target.size(); ++t) {
            // it's simpler to always have the adjacency constraints, even
            // if the assignment is forbidden
            _proof->emit_model_comment("* adjacency " + std::to_string(p) + " maps to " + std::to_string(t));

            // if p can be mapped to t, then each neighbour of p...
            for (int q = 0; q < pattern.size(); ++q)
                if (pattern.adjacent(p, q)) {
                    // ... must be mapped to a neighbour of t. A target self-loop
                    // (u == t) is kept in the sum, so a loop-preserving mapping
                    // satisfies the constraint (this matches the verified CakePB
                    // encoding; see issue #49).
                    emit_adjacency_constraint(p, q, t, target_neighbours[t]);
                }

            // same for non-adjacency for induced
            if (params.induced) {
                for (int q = 0; q < pattern.size(); ++q)
                    if (q != p && ! pattern.adjacent(p, q)) {
                        // ... must be mapped to a non-neighbour of t. t itself counts as
                        // a non-neighbour exactly when it has no self-loop, so the
                        // permitted set is just the non-neighbours of t (the same test
                        // the q == p case below uses). Under full injectivity q cannot
                        // share t with p anyway, so whether t is in the set is moot; but
                        // under local injectivity p and q may both map to a loopless t,
                        // and that is a legitimate induced non-edge (t is not adjacent to
                        // itself), so t must stay in the set or the model wrongly rejects
                        // it.
                        vector<int> permitted;
                        for (int u = 0; u < target.size(); ++u)
                            if (! target.adjacent(t, u))
                                permitted.push_back(u);
                        emit_adjacency_constraint(p, q, t, permitted);
                    }

                // the q == p case of non-edge preservation: a non-loopy pattern
                // vertex cannot map to a loopy target, since induced isomorphism
                // requires loop(p) == loop(t). The loop above skips q == p, and the
                // edge loop only constrains a loopy p, so without this the model
                // admits invalid induced mappings (issue #56). p -> t then forces p
                // onto a non-neighbour of t; with t a neighbour of itself and
                // at-most-one-value, that is a contradiction.
                if (! pattern.adjacent(p, p) && target.adjacent(t, t)) {
                    vector<int> permitted;
                    for (int u = 0; u < target.size(); ++u)
                        if (! target.adjacent(t, u))
                            permitted.push_back(u);
                    emit_adjacency_constraint(p, p, t, permitted);
                }
            }

            // On a directed pattern, the rows above only look along arcs leaving p, but the
            // searcher also narrows p's in-neighbours to in-neighbours of t (and, induced, its
            // non-in-neighbours to non-in-neighbours of t), and the exact-path graphs count
            // directed walks into p. So the model also says this for each arc q -> p: if p maps
            // to t, then q maps to an in-neighbour of t (and the same for non-arcs, induced).
            // These follow from the out-edge rows of q, so they change no solution; on an
            // undirected pattern they are the out-edge rows of the reverse arcs, already there.
            // A self-loop (q == p) says the same thing either way round, so it is not repeated.
            if (_directed) {
                for (int q = 0; q < pattern.size(); ++q)
                    if (q != p && pattern.adjacent(q, p))
                        emit_adjacency_constraint(p, q, t, target_in_neighbours[t], true);

                if (params.induced) {
                    for (int q = 0; q < pattern.size(); ++q)
                        if (q != p && ! pattern.adjacent(q, p)) {
                            vector<int> permitted;
                            for (int u = 0; u < target.size(); ++u)
                                if (! target.adjacent(u, t))
                                    permitted.push_back(u);
                            emit_adjacency_constraint(p, q, t, permitted, true);
                        }
                }
            }
        }
    }

    // declare the projected set (the assignment variables) so the proof's
    // solution count is in terms of the high-level mapping
    _proof->emit_preserved_assignment_variables();

    // output the model file
    _proof->finalise_model();

    // Assumptions go into the proof, not the model: the model is still the problem we were
    // asked about, and VeriPB reports that a conclusion was reached under assertions. They come
    // before anything else, so that everything derived may use them.
    for (auto & [p_name, t_name] : params.assumptions) {
        auto p = vertex_from_user(pattern, p_name, "pattern"), t = vertex_from_user(target, t_name, "target");
        _proof->emit_proof_directive("% assuming " + _pattern_names[p] + " maps to " + _target_names[t]);
        _proof->emit_proof_line("a 1 x" + _proof->variable_name(p, t) + " >= 1 ;");
    }
}

auto HomomorphismProofs::derive_loop_fixed_adjacencies() -> void
{
    // Derive the loop-cancelled form of each loopy adjacency constraint, so the degree,
    // supplemental-graph and distance-3 derivations can sum them into pols without a stray
    // "maps to the loopy target" term (issue #56).
    //
    // This is deferred out of emit_model (the OPB stays complete and is emitted up front,
    // but these are PBP *derivations*) until the search step runs it, just before the first
    // @adj-citing pol. A cheap concluding step (pattern-too-big, target-loop, clique) then
    // pays nothing for it: its refutation cites injectivity, never adjacency. For any
    // instance that does reach search nothing is emitted to the proof in between, so the
    // proof is byte-identical -- this only removes the derivations on an early conclusion
    // (e.g. the induced pattern-bigger-than-target case, where they were all dead).
    //
    // Mechanism: before issue #49 the adjacency constraint left the target's self-loop term
    // out, so it could be summed into a pol cleanly. We now keep that term (so a loop->loop
    // mapping satisfies the model), but it then appears as a stray "q maps to the loopy
    // target" term in every pol. For each adjacency constraint over a loopy target t, derive
    // the loop-cancelled version -- ~x_p_t together with the neighbours of t other than t --
    // which follows from the constraint plus injectivity on t (mapping p to t forbids q from
    // also mapping to t), under a label of its own, and point the adjacency cache at it, so
    // every later citation picks up the loop-cancelled form. (It used to take over the
    // original's label, which VeriPB allows, but labels are now defined exactly once.) The
    // original loop-bearing constraint stays in the database so solutions still satisfy the
    // model. The loop-cancelled form relies on global injectivity on t, so it is only derived
    // when the model has it. Local injectivity does not give it, but under local injectivity
    // the pol-summing filters that would need it are disabled anyway (issue #58). Without any
    // injectivity it is not even true -- p and q can both map to a looped t -- and RUP rightly
    // rejects it; nothing that would cite it runs there either.
    if (! _injective)
        return;

    auto & adjacency = _adjacency;
    for (auto & [key, label] : adjacency.labels) {
        auto & [g, p, q, t] = key;
        // a pattern self-loop edge (p == q) has its loop term pinned by at-most-one rather
        // than injectivity, and is not summed into the supplemental/degree pols; skip it.
        if (p == q)
            continue;
        auto pit = adjacency.permitted.find(key);
        if (pit == adjacency.permitted.end())
            continue;
        if (std::find(pit->second.begin(), pit->second.end(), t) == pit->second.end())
            continue; // t is not a neighbour of itself: no loop term to cancel
        auto loop_free = label + "_loopfree";
        std::string line = loop_free + " rup 1 ~x" + _proof->variable_name(p, t);
        for (auto & u : pit->second)
            if (u != t)
                line += " 1 x" + _proof->variable_name(q, u);
        line += " >= 1 ;";
        _proof->emit_proof_line(line);
        label = loop_free;
        // (The original loop-bearing constraint is now redundant, but it is left in place:
        // deleting it needs `del id <number>`, and that number does not correspond to the
        // same constraint in CakePB's independently-numbered OPB, so the deletion breaks the
        // verified-pipeline elaboration. The extra constraint is cheap.)
    }
}

auto HomomorphismProofs::prove_no_clique(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned pattern_size,
    unsigned target_size, const HomomorphismParams & params, unsigned g, int p, int tt) -> void
{
    vector<NamedVertex> p_clique;
    map<int, NamedVertex> t_clique_neighbourhood;
    unsigned decide_size;

    {
        vector<int> include(pattern_size, -1), invinclude(pattern_size, 0);
        int count = 0;
        for (int w = 0; w < int(pattern_size); ++w)
            if (w != p && graphs.pattern_graph_rows[w * max_graphs + g].test(p)) {
                include[w] = count;
                invinclude[count] = w;
                ++count;
            }

        InputGraph gv(count, false, false);
        for (unsigned f = 0; f < pattern_size; ++f)
            if (include[f] != -1)
                for (auto t : graphs.pattern_graph_rows[f * max_graphs + g])
                    if (f != t && include[t] != -1)
                        gv.add_edge(include[f], include[t]);

        CliqueParams clique_params;
        clique_params.timeout = params.timeout;
        clique_params.start_time = steady_clock::now();
        clique_params.restarts_schedule = make_unique<NoRestartsSchedule>();
        auto result = solve_clique_problem(gv, clique_params);
        for (auto & v : result.clique)
            p_clique.push_back(pattern_vertex(invinclude[v]));
        decide_size = result.clique.size();
    }

    {
        vector<int> include(target_size, -1), invinclude(target_size, 0);
        int count = 0;
        for (int w = 0; w < int(target_size); ++w)
            if (w != tt && graphs.target_graph_rows[w * max_graphs + g].test(tt)) {
                t_clique_neighbourhood.emplace(count, target_vertex(w));
                include[w] = count;
                invinclude[count] = w;
                ++count;
            }

        // The hom-clique proof's objective and non-edge lines are RUP steps over this graph's
        // adjacency rows, with antecedents p at tt and each clique vertex at each neighbour
        // of tt. On a supplemental graph those rows are emitted lazily, so emit any still
        // pending first (on a directed pattern this includes the transposed rows, which the
        // objective needs, since the clique is among vertices with p in their rows).
        if (g != 0) {
            bool emitted_any = false;
            auto materialise_antecedent = [&](int a, int b) {
                auto it = _pending_by_antecedent.find(pair<int, int>{a, b});
                if (it == _pending_by_antecedent.end())
                    return;
                auto keys = move(it->second);
                _pending_by_antecedent.erase(it);
                for (auto & key : keys)
                    emitted_any = materialise_one(key) || emitted_any;
            };
            materialise_antecedent(p, tt);
            for (auto & q : p_clique)
                for (auto & [_, f] : t_clique_neighbourhood)
                    materialise_antecedent(q.first, f.first);
            if (emitted_any && _proof->active_level() != 0)
                _proof->emit_proof_directive("setlvl " + std::to_string(_proof->active_level()) + ";");
        }

        _proof->prepare_hom_clique_proof(pattern_vertex(p), target_vertex(tt), decide_size);

        InputGraph gv(count, false, false);
        for (unsigned f = 0; f < target_size; ++f)
            if (include[f] != -1)
                for (unsigned t = 0; t < target_size; ++t) {
                    if (f != t && include[t] != -1) {
                        // an arc either way makes an edge of the clique graph, so on a
                        // directed target a non-edge needs both rows checked
                        if (graphs.target_graph_rows[f * max_graphs + g].test(t))
                            gv.add_edge(include[f], include[t]);
                        else if (f < t && ! graphs.target_graph_rows[t * max_graphs + g].test(f))
                            _proof->add_hom_clique_non_edge(
                                pattern_vertex(p), target_vertex(tt),
                                p_clique, target_vertex(f), target_vertex(t));
                    }
                }

        _proof->start_hom_clique_proof(pattern_vertex(p), move(p_clique), target_vertex(tt), move(t_clique_neighbourhood));

        CliqueParams clique_params;
        clique_params.timeout = params.timeout;
        clique_params.start_time = steady_clock::now();
        clique_params.decide = make_optional(decide_size);
        clique_params.restarts_schedule = make_unique<NoRestartsSchedule>();
        clique_params.extend_proof = _proof;
        clique_params.proof_is_for_hom = true;

        auto result = solve_clique_problem(gv, clique_params);
        if (result.complete && ! result.clique.empty())
            throw ProofError{"Oops, found a clique that shound't exist"};
        _proof->finish_hom_clique_proof(pattern_vertex(p), target_vertex(tt), decide_size);
    }
}

auto HomomorphismProofs::ensure_supplemental_adjacency(const ProcessedGraphsData & graphs, unsigned max_graphs,
    int g, int p, int q, int t) -> void
{
    // present already (it is the kept constraint, the original graph, or elision is off): nothing to do.
    auto & adjacency = _adjacency;
    // with lazy emission the kept constraint for this head may still be pending; if (g,p,q,t)
    // is itself the kept one, materialising it makes it present and we are done.
    materialise_one(std::tuple<long, long, long, long>{g, p, q, t});
    if (adjacency.labels.contains(std::tuple<long, long, long, long>{g, p, q, t}))
        return;

    // no kept supplemental constraint for this head means we never emitted (or could emit) a
    // supplemental adjacency line here -- e.g. the original graph (g 0), or a distance-2 /
    // k4 graph, which carry no adjacency lines. The degree/NDS pigeonhole already tolerates a
    // missing term in those cases, so leave it missing (matches the no-elision behaviour).
    auto kept = _kept_supplemental_slot.find(pair{p, q});
    if (kept == _kept_supplemental_slot.end())
        return;

    // otherwise it was elided in favour of a stronger same-head one (in graph from_g, a
    // narrower target set). The wider graph-g constraint follows from the narrower by a single
    // implication step, so derive it that way, citing the kept constraint by its label.
    int from_g = int(kept->second);
    // the kept (stronger) constraint we weaken from may itself still be pending; emit it first.
    materialise_one(std::tuple<long, long, long, long>{from_g, p, q, t});
    auto from_label = adjacency.labels.at(std::tuple<long, long, long, long>{from_g, p, q, t});
    std::string adj_label = "@g" + std::to_string(g) + "adj" + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " ia 1 ~x" + _proof->variable_name(p, t);
    for (auto u : graphs.target_graph_rows[t * max_graphs + g]) {
        if (int(u) != t)
            line += " 1 x" + _proof->variable_name(q, int(u));
    }
    line += " >= 1 : " + from_label + " ;";
    auto id = _proof->emit_proof_line(line);
    adjacency.labels.emplace(std::tuple<long, long, long, long>{g, p, q, t}, adj_label);
    adjacency.ids.emplace(std::tuple<long, long, long, long>{g, p, q, t}, id);
    _pending_transient_adjacencies.emplace_back(g, p, q, t);
}

auto HomomorphismProofs::forget_transient_supplemental_adjacencies() -> void
{
    auto & adjacency = _adjacency;
    for (auto & [g, p, q, t] : _pending_transient_adjacencies) {
        std::tuple<long, long, long, long> key{g, p, q, t};
        _proof->emit_proof_directive("del id " + std::to_string(adjacency.ids.at(key)) + " ;");
        adjacency.labels.erase(key);
        adjacency.ids.erase(key);
    }
    _pending_transient_adjacencies.clear();
}

auto HomomorphismProofs::prepare_clique_shortcut(const InputGraph & pattern, const InputGraph & target,
    const vector<int> & removal_order, const vector<int> & core) -> void
{
    int k = pattern.size(), n = target.size();

    _proof->emit_proof_directive("% the pattern is a clique, so we are solving clique on the target");

    // Without injectivity, "at most one pattern vertex maps to t" is not in the model, but it
    // follows from adjacency when t has no loop: two adjacent pattern vertices on t would need
    // t to be its own neighbour. The clique shortcut only runs without injectivity when the
    // target is loopless. Nothing cites these lines: the second red below needs one of them
    // (or @inj_t) to be in the database when VeriPB checks it.
    if (! _injective) {
        if (target.loopy())
            throw ProofError{"Oops, there's a bug: clique shortcut without injectivity on a loopy target"};

        for (int t = 0; t < n; ++t) {
            if (k < 2)
                continue;
            map<pair<int, int>, long> pairwise;
            for (int p = 0; p < k; ++p)
                for (int q = p + 1; q < k; ++q) {
                    auto id = _proof->emit_proof_line("rup 1 ~x" + _proof->variable_name(p, t) + " 1 ~x" + _proof->variable_name(q, t) + " >= 1 ;");
                    pairwise.emplace(pair{p, q}, id);
                    pairwise.emplace(pair{q, p}, id);
                }

            if (k > 2) {
                // the usual at-most-one from pairwise: grow it a pattern vertex at a time
                string pol = "pol " + std::to_string(pairwise.at(pair{0, 1}));
                for (int i = 2; i < k; ++i) {
                    pol += " " + std::to_string(i) + " *";
                    for (int j = 0; j < i; ++j)
                        pol += " " + std::to_string(pairwise.at(pair{i, j})) + " +";
                    pol += " " + std::to_string(i + 1) + " d";
                }
                _proof->emit_proof_line(pol + " ;");
            }
        }
    }

    // Names for the "t is used" variables. Anything that cannot collide with an assignment
    // variable will do; vertex names are arbitrary strings, so check rather than hope.
    set<string> taken;
    for (int p = 0; p < k; ++p)
        for (int t = 0; t < n; ++t)
            taken.insert(_proof->variable_name(p, t));
    string prefix = "used_";
    auto collides = [&]() {
        for (int t = 0; t < n; ++t)
            if (taken.contains(prefix + _target_names[t]))
                return true;
        return false;
    };
    while (collides())
        prefix += "_";

    _clique_used_names.clear();
    _clique_used_implies_mapped.clear();
    _clique_neighbourhood_lines.clear();
    vector<long> used_at_least_mapped;
    for (int t = 0; t < n; ++t) {
        auto used = prefix + _target_names[t];
        _clique_used_names.push_back(used);

        // used_t -> some pattern vertex maps to t
        string line = "red 1 ~x" + used;
        for (int p = 0; p < k; ++p)
            line += " 1 x" + _proof->variable_name(p, t);
        line += " >= 1 : x" + used + " -> 0 ;";
        _clique_used_implies_mapped.push_back(_proof->emit_proof_line(line));

        // used_t >= the number of pattern vertices mapped to t, which is at most one
        line = "red 1 x" + used;
        for (int p = 0; p < k; ++p)
            line += " 1 ~x" + _proof->variable_name(p, t);
        line += " >= " + std::to_string(k) + " : x" + used + " -> 1 ;";
        used_at_least_mapped.push_back(_proof->emit_proof_line(line));
    }

    // Peel off the vertices outside the core, in the order they were removed. When t went, it
    // had fewer than k-1 neighbours not already gone, but p -> t needs the other k-1 pattern
    // vertices on distinct neighbours of t. Summing the adjacency constraints from p -> t with
    // "each neighbour w counts the pattern vertices on it" for every w gives
    //     (k-1) ~x_p_t + sum_w used_w + sum_w ~x_p_w >= k-1 + |N(t)|,
    // where the ~x_p_w are all true once p -> t, and the used_w of a vertex already gone are
    // false, so that p -> t is RUP-refuted. (A loop on t leaves an x_q_t term from each
    // adjacency constraint, but the shortcut only allows a loopy target under injectivity, and
    // @inj_t falsifies those during the RUP, so it is one of the hints.) Then used_t has no
    // pattern vertex to come from.
    if (! removal_order.empty())
        _proof->emit_proof_directive("% peeling the target down to its " + std::to_string(k - 1) + "-core");
    vector<vector<int>> neighbours(n);
    if (! removal_order.empty())
        target.for_each_edge([&](int f, int t, std::string_view) {
            if (f != t)
                neighbours[f].push_back(t);
        });
    // Every RUP here is hinted: an unhinted RUP propagates over the whole database, and there
    // are k+1 of these for each vertex peeled off, which on a large sparse target is most of it.
    vector<long> not_used;
    map<int, long> not_used_line;
    for (auto & t : removal_order) {
        vector<long> not_mapped;
        for (int p = 0; p < k; ++p) {
            string pol = "pol";
            bool first = true;
            auto add = [&](const string & term) {
                pol += " " + term + (first ? "" : " +");
                first = false;
            };
            for (int q = 0; q < k; ++q)
                if (q != p)
                    add(_adjacency.labels.at(std::tuple<long, long, long, long>{0, p, q, t}));
            for (auto & w : neighbours[t])
                add(std::to_string(used_at_least_mapped[w]));
            string hints = _proof->at_most_one_value_label(p);
            if (target.adjacent(t, t))
                hints += " " + _proof->injectivity_label(t);
            if (! first)
                hints += " " + std::to_string(_proof->emit_proof_line(pol + " ;"));
            for (auto & w : neighbours[t])
                if (auto l = not_used_line.find(w); l != not_used_line.end())
                    hints += " " + std::to_string(l->second);
            not_mapped.push_back(_proof->emit_proof_line("rup 1 ~x" + _proof->variable_name(p, t) + " >= 1 : " + hints + " ;"));
        }
        string hints = std::to_string(_clique_used_implies_mapped[t]);
        for (auto & l : not_mapped)
            hints += " " + std::to_string(l);
        auto line = _proof->emit_proof_line("rup 1 ~x" + _clique_used_names[t] + " >= 1 : " + hints + " ;");
        not_used.push_back(line);
        not_used_line.emplace(t, line);
    }

    // every pattern vertex maps somewhere, and each target vertex counts the pattern vertices
    // mapped to it, so at least k target vertices are used, none of them outside the core
    string objective = "pol";
    bool first = true;
    auto add = [&](const string & term) {
        objective += " " + term + (first ? "" : " +");
        first = false;
    };
    for (int p = 0; p < k; ++p)
        add(_proof->at_least_one_value_label(p));
    for (int t = 0; t < n; ++t)
        add(std::to_string(used_at_least_mapped[t]));
    for (auto & l : not_used)
        add(std::to_string(l));
    auto objective_line = _proof->emit_proof_line(objective + " ;");

    vector<string> core_names;
    for (auto & t : core)
        core_names.push_back(_clique_used_names[t]);
    _proof->create_clique_encoding_for_hom(core_names, objective_line,
        [this, &pattern, &target, core](int a, int b) { return clique_shortcut_non_edge(pattern, target, core[a], core[b]); });
}

auto HomomorphismProofs::clique_shortcut_non_edge(const InputGraph & pattern, const InputGraph & target, int a, int b) -> string
{
    // The clause comes by RUP from either endpoint's neighbourhood lines, so reuse whichever
    // endpoint already has them.
    if (! _clique_neighbourhood_lines.contains(a) && _clique_neighbourhood_lines.contains(b))
        std::swap(a, b);

    if (! _clique_neighbourhood_lines.contains(a)) {
        int k = pattern.size(), n = target.size();

        // For each pattern vertex p, "p -> a means no non-neighbour of a is used":
        //     k ~x_p_a + sum over non-neighbours b of a of ~used_b >= (number of them).
        // Each used_b needs some pattern vertex on b. p itself is not (at most one value),
        // and nor is any other q, because p -> a puts q in N(a) (adjacency, plus at most one
        // value). Summing those, the terms that do not mention a non-neighbour of a cancel
        // out up to the literal axioms added at the end.
        vector<long> lines;
        for (int p = 0; p < k; ++p) {
            vector<string> terms;
            for (int u = 0; u < n; ++u)
                if (u != a && ! target.adjacent(a, u))
                    terms.push_back(std::to_string(_clique_used_implies_mapped[u]));
            for (int q = 0; q < k; ++q)
                if (q != p) {
                    terms.push_back(_adjacency.labels.at(std::tuple<long, long, long, long>{0, p, q, a}));
                    terms.push_back(_proof->at_most_one_value_label(q));
                    if (! target.adjacent(a, a))
                        terms.push_back("x" + _proof->variable_name(q, a));
                }
            terms.push_back(_proof->at_most_one_value_label(p));
            for (int u = 0; u < n; ++u)
                if (u != a && target.adjacent(a, u))
                    terms.push_back("x" + _proof->variable_name(p, u));

            string pol = "pol " + terms.at(0);
            for (unsigned i = 1; i < terms.size(); ++i)
                pol += " " + terms[i] + " +";
            lines.push_back(_proof->emit_proof_line(pol + " ;"));
        }
        _clique_neighbourhood_lines.emplace(a, move(lines));
    }

    // used_a and used_b: used_b falsifies every x_p_a by a neighbourhood line, and then used_a
    // has nowhere to come from. Hinted, because an unhinted RUP propagates over the whole
    // database, which grows with every neighbourhood line, and checking went quadratic.
    string hints = std::to_string(_clique_used_implies_mapped[a]);
    for (auto & l : _clique_neighbourhood_lines.at(a))
        hints += " " + std::to_string(l);
    return std::to_string(_proof->emit_proof_line("rup 1 ~x" + _clique_used_names[a] + " 1 ~x" + _clique_used_names[b] + " >= 1 : " + hints + " ;"));
}

auto HomomorphismProofs::model_adjacency_permitted(const ModelAdjacencyRow & row) const -> const std::vector<long> &
{
    return _adjacency.permitted.at(std::tuple<long, long, long, long>{row.slot, row.p, row.q, row.t});
}

auto HomomorphismProofs::model_adjacency_labels() const -> const std::vector<ModelAdjacencyRow> &
{
    return _model_adjacency_labels;
}

// Graphlet supplemental graphs (see dev_docs/graphlet-supplementals.md). A copy of a connected graphlet on k = 3 or 4 vertices is
// an edge subset; it relates the pair at its positions 0 and 1 as E if they are adjacent in the copy,
// N if not. In a copy, an anchor is an extra vertex (position 2, or 3 when k = 4) with the most copy
// edges to positions 0 and 1: there is one, of weight 2, or two, of weight 1 each, so every copy
// weighs 2, and an injective homomorphism maps a copy anchored at x to a distinct copy anchored at
// x's image, with the same weight. By connectivity an anchor has a copy edge to position 0 or 1, and
// the other extra has one to position 0, 1 or 2.
//
// Row (g, p, q, t): restrict q to a region R around t (adjacency, or two or three hops), then for each
// u in R outside T_g(t), refute p -> t and q -> u (graphlet_lemma): with m < C target copies of (t,
// u), take m + 1 pattern copies of (p, q). For each pattern anchor x, of weight g(x), x goes to the
// intersection Z(x) of the neighbourhoods of its pattern neighbours' images among t and u; each z in
// Z(x) at which the copies anchored at x cannot all land (the inner pigeonhole over their other
// extras y, each confined by its own adjacency rows) is cancelled; and the outer pigeonhole over the
// anchors, with injectivity, then fails, since the anchors weigh 2(m + 1) and the remaining images at
// most 2m.
namespace gss::innards
{
    struct GraphletProofData
    {
        int relation;
        unsigned threshold;
        int k;
        unsigned n_p, n_t;
        std::vector<SVOBitset> pat, tgt, tgt_row;

        // by k and present-pair mask over the positions' pairs: each copy's anchors (bit 0 for
        // position 2, bit 1 for position 3)
        std::array<std::vector<std::vector<unsigned>>, 5> table;

        struct Copy
        {
            int x, y;
            unsigned anchors;
        };
        std::map<std::pair<int, int>, std::vector<Copy>> pattern_copies;
    };
}

namespace
{
    struct GraphletType
    {
        int k;
        std::array<int, 4> degrees;
    };
    // The same types, in the same order, as the builder's table in homomorphism_model.cc: kept
    // separate, so that a slip in either shows up as a proof that does not verify.
    constexpr std::array<GraphletType, 8> graphlet_types{{{3, {1, 1, 2, 0}}, {3, {2, 2, 2, 0}}, {4, {1, 1, 1, 3}},
        {4, {1, 1, 2, 2}}, {4, {1, 2, 2, 3}}, {4, {2, 2, 2, 2}}, {4, {2, 2, 3, 3}}, {4, {3, 3, 3, 3}}}};

    // sorts the first k <= 4 entries (by hand: std::sort(begin, begin + k) draws a spurious
    // -Warray-bounds from GCC, which cannot see that k <= 4)
    auto graphlet_sort_first(std::array<int, 4> & a, int k) -> void
    {
        for (int i = 1; i < k; ++i)
            for (int j = i; j > 0 && a[j - 1] > a[j]; --j)
                std::swap(a[j - 1], a[j]);
    }

    auto graphlet_pairs(int k) -> std::vector<std::pair<int, int>>
    {
        std::vector<std::pair<int, int>> pr;
        for (int i = 0; i < k; ++i)
            for (int j = i + 1; j < k; ++j)
                pr.emplace_back(i, j);
        return pr;
    }

    // the present-pair mask of the vertices vs (positions 0..k-1) in adjacency rows adj
    auto graphlet_mask(const std::vector<SVOBitset> & adj, const std::array<int, 4> & vs, int k) -> unsigned
    {
        unsigned mask = 0, e = 0;
        for (int i = 0; i < k; ++i)
            for (int j = i + 1; j < k; ++j, ++e)
                if (adj[vs[i]].test(vs[j]))
                    mask |= 1u << e;
        return mask;
    }

    struct TargetCopies
    {
        unsigned m = 0;
        std::map<int, unsigned> f; // weight anchored at z
        std::map<std::pair<int, int>, unsigned> m_zw; // weight anchored at z with other extra w
    };
}

auto HomomorphismProofs::graphlet_pol(const std::vector<std::pair<std::string, long>> & terms) -> long
{
    std::string pol = "pol";
    bool first = true;
    for (auto & [label, mult] : terms) {
        if (mult <= 0)
            continue;
        pol += " " + label;
        if (mult != 1)
            pol += " " + std::to_string(mult) + " *";
        if (! first)
            pol += " +";
        first = false;
    }
    if (first)
        throw ProofError{"Oops, there's a bug: empty graphlet pol"};
    return _proof->emit_proof_line(pol + " s ;");
}

auto HomomorphismProofs::prove_graphlet_graph(const ProcessedGraphsData & graphs, unsigned max_graphs, unsigned slot, int relation,
    unsigned threshold) -> void
{
    const unsigned pattern_size = _pattern_names.size();
    const unsigned target_size = _target_names.size();

    auto data = make_shared<GraphletProofData>();
    data->relation = relation;
    data->threshold = threshold;
    data->k = graphlet_types[relation / 2].k;
    data->n_p = pattern_size;
    data->n_t = target_size;
    for (unsigned p = 0; p < pattern_size; ++p) {
        data->pat.push_back(graphs.pattern_graph_rows[p * max_graphs + 0]);
        data->pat.back().reset(p);
    }
    for (unsigned t = 0; t < target_size; ++t) {
        data->tgt.push_back(graphs.target_graph_rows[t * max_graphs + 0]);
        data->tgt.back().reset(t);
        data->tgt_row.push_back(graphs.target_graph_rows[t * max_graphs + slot]);
    }

    // the table of copies by present-pair mask
    for (int k = 3; k <= 4; ++k) {
        auto pr = graphlet_pairs(k);
        int e_count = pr.size();
        auto & tab = data->table[k];
        tab.assign(1u << e_count, {});
        if (k != data->k)
            continue;
        std::array<int, 4> want = graphlet_types[relation / 2].degrees;
        graphlet_sort_first(want, k);
        for (unsigned present = 0; present < (1u << e_count); ++present)
            for (unsigned sub = present;; sub = (sub - 1) & present) {
                std::array<int, 4> deg{0, 0, 0, 0};
                for (int e = 0; e < e_count; ++e)
                    if (sub >> e & 1)
                        ++deg[pr[e].first], ++deg[pr[e].second];
                std::array<int, 4> sorted = deg;
                graphlet_sort_first(sorted, k);
                bool kind_ok = (relation % 2 == 0) == bool(sub & 1u);
                if (kind_ok && std::equal(sorted.begin(), sorted.begin() + k, want.begin())) {
                    unsigned anchors = 1;
                    if (k == 4) {
                        // copy edges from positions 2 and 3 to positions 0 and 1
                        int c2 = 0, c3 = 0;
                        for (int e = 0; e < e_count; ++e)
                            if (sub >> e & 1) {
                                auto [a, b] = pr[e];
                                if (a <= 1 && b == 2)
                                    ++c2;
                                if (a <= 1 && b == 3)
                                    ++c3;
                            }
                        anchors = c2 > c3 ? 1u : c3 > c2 ? 2u
                                                         : 3u;
                    }
                    tab[present].push_back(anchors);
                }
                if (sub == 0)
                    break;
            }
    }

    for (unsigned p = 0; p < pattern_size; ++p)
        for (unsigned q = 0; q < pattern_size; ++q) {
            if (p == q || ! graphs.pattern_graph_rows[p * max_graphs + slot].test(q))
                continue;
            for (unsigned t = 0; t < target_size; ++t) {
                int slot_i = int(slot), p_i = int(p), q_i = int(q), t_i = int(t);
                register_supplemental(std::tuple<long, long, long, long>{slot_i, p_i, q_i, t_i}, p_i, t_i,
                    [this, data, slot_i, p_i, q_i, t_i]() { emit_graphlet_row(data, slot_i, p_i, q_i, t_i); });
            }
        }
}

auto HomomorphismProofs::graphlet_lemma(GraphletProofData & data, int p, int q, int t, int u) -> long
{
    const int k = data.k;
    auto lit = [&](bool neg, int v, int w) { return std::string{neg ? " 1 ~x" : " 1 x"} + _proof->variable_name(v, w); };
    auto adj = [&](int v, int img, int y) { return _adjacency.labels.at(std::tuple<long, long, long, long>{0, v, y, img}); };

    // copies over vertices a, b (positions 0, 1) in adjacency adj_rows: calls f(x, y, anchors) for
    // each, y = -1 when k = 3
    auto for_each_copy = [&](const std::vector<SVOBitset> & rows, int a, int b, auto && f) {
        auto s = rows[a];
        s |= rows[b];
        s.reset(a);
        s.reset(b);
        for (auto x : s) {
            if (k == 3) {
                for (auto anchors : data.table[3][graphlet_mask(rows, {a, b, int(x), 0}, 3)])
                    if (! f(int(x), -1, anchors))
                        return;
                continue;
            }
            auto c = s;
            c |= rows[x];
            c.reset(a);
            c.reset(b);
            c.reset(x);
            for (auto y : c) {
                if (s.test(y) && y < x)
                    continue;
                for (auto anchors : data.table[4][graphlet_mask(rows, {a, b, int(x), int(y)}, 4)])
                    if (! f(int(x), int(y), anchors))
                        return;
            }
        }
    };

    // the target's copies of (t, u)
    TargetCopies tc;
    for_each_copy(data.tgt, t, u, [&](int z, int w, unsigned anchors) {
        ++tc.m;
        unsigned weight = anchors == 3 ? 1 : 2;
        if (anchors & 1) {
            tc.f[z] += weight;
            if (w != -1)
                tc.m_zw[{z, w}] += weight;
        }
        if (anchors & 2) {
            tc.f[w] += weight;
            tc.m_zw[{w, z}] += weight;
        }
        return true;
    });
    if (tc.m >= data.threshold)
        throw ProofError{"Oops, there's a bug: graphlet lemma for a pair with enough copies"};

    // the pattern's copies of (p, q), best first: anchors adjacent to both p and q confine them most
    auto & pcs = data.pattern_copies[{p, q}];
    if (pcs.empty()) {
        for_each_copy(data.pat, p, q, [&](int x, int y, unsigned anchors) {
            pcs.push_back({x, y, anchors});
            // a lemma needs at most threshold copies, and a few to spare lets the sort pick good ones
            return pcs.size() < std::max<std::size_t>(256, data.threshold);
        });
        auto score = [&](const GraphletProofData::Copy & c) {
            int s = 2;
            for (int i = 0; i < 2; ++i)
                if (c.anchors >> i & 1) {
                    int a = i == 0 ? c.x : c.y;
                    s = std::min(s, int(data.pat[a].test(p)) + int(data.pat[a].test(q)));
                }
            return s;
        };
        std::stable_sort(pcs.begin(), pcs.end(), [&](const auto & a, const auto & b) { return score(a) > score(b); });
    }
    if (pcs.size() < tc.m + 1)
        throw ProofError{"Oops, there's a bug: too few pattern graphlet copies"};
    unsigned use = tc.m + 1;

    // anchors and their weights, and for each anchor, the other extras and their weights
    std::map<int, long> g_of;
    std::map<int, std::map<int, long>> others;
    for (unsigned i = 0; i < use; ++i) {
        auto & c = pcs[i];
        long weight = c.anchors == 3 ? 1 : 2;
        if (c.anchors & 1) {
            g_of[c.x] += weight;
            if (c.y != -1)
                others[c.x][c.y] += weight;
        }
        if (c.anchors & 2) {
            g_of[c.y] += weight;
            others[c.y][c.x] += weight;
        }
    }

    // a domain clause: given the images of y's pattern neighbours among `placed`, y goes to the
    // intersection of their neighbourhoods, less the placed images. assumed: the literals ~x_v_img
    // written into the clause (all of placed). Returns the clause's line and the set.
    auto domain_clause = [&](int y, const std::vector<std::pair<int, int>> & placed) -> std::pair<long, SVOBitset> {
        SVOBitset inter(data.n_t, 0);
        bool first = true;
        std::vector<std::pair<std::string, long>> terms;
        for (auto & [v, img] : placed)
            if (data.pat[v].test(y)) {
                terms.emplace_back(adj(v, img, y), 1);
                if (first)
                    inter = data.tgt[img];
                else
                    inter &= data.tgt[img];
                first = false;
            }
        if (first)
            throw ProofError{"Oops, there's a bug: graphlet extra with no placed neighbour"};
        if (terms.size() > 1)
            terms.emplace_back(_proof->at_most_one_value_label(y), long(terms.size()) - 1);
        for (auto & [v, img] : placed)
            if (inter.test(img)) {
                terms.emplace_back(_proof->injectivity_label(img), 1);
                inter.reset(img);
            }
        auto sum = graphlet_pol(terms);
        std::string line = "ia";
        for (auto & [v, img] : placed)
            line += lit(true, v, img);
        for (auto w : inter)
            line += lit(false, y, int(w));
        line += " >= 1 : " + std::to_string(sum) + " ;";
        return {_proof->emit_proof_line(line), inter};
    };

    std::vector<std::pair<int, int>> pq_placed{{p, t}, {q, u}};
    std::vector<std::pair<std::string, long>> outer_terms;
    std::map<int, long> outer_m;
    long outer_g = 0;
    for (auto & [x, gx] : g_of) {
        auto [cx, zs] = domain_clause(x, pq_placed);
        std::vector<long> cancels;
        if (k == 4) {
            auto & ys = others.at(x);
            long gsum = 0;
            for (auto & [y, my] : ys)
                gsum += my;
            for (auto z : SVOBitset{zs}) {
                // the inner pigeonhole, if it works here
                std::vector<std::pair<int, int>> placed{{p, t}, {q, u}, {x, int(z)}};
                std::map<int, long> inner_m;
                for (auto & [y, my] : ys) {
                    SVOBitset d(data.n_t, 0);
                    bool first = true;
                    for (auto & [v, img] : placed)
                        if (data.pat[v].test(y)) {
                            if (first)
                                d = data.tgt[img];
                            else
                                d &= data.tgt[img];
                            first = false;
                        }
                    for (auto & [v, img] : placed)
                        d.reset(img);
                    for (auto w : d)
                        inner_m[int(w)] = std::max(inner_m[int(w)], my);
                }
                long msum = 0;
                for (auto & [w, mw] : inner_m)
                    msum += mw;
                if (gsum <= msum)
                    continue;
                std::vector<std::pair<std::string, long>> inner_terms;
                for (auto & [y, my] : ys)
                    inner_terms.emplace_back(std::to_string(domain_clause(y, placed).first), my);
                for (auto & [w, mw] : inner_m)
                    inner_terms.emplace_back(_proof->injectivity_label(w), mw);
                auto sum = graphlet_pol(inner_terms);
                cancels.push_back(_proof->emit_proof_line("ia" + lit(true, p, t) + lit(true, q, u) + lit(true, x, int(z)) +
                    " >= 1 : " + std::to_string(sum) + " ;"));
                zs.reset(z);
            }
        }
        if (! cancels.empty()) {
            std::vector<std::pair<std::string, long>> terms{{std::to_string(cx), 1}};
            for (auto c : cancels)
                terms.emplace_back(std::to_string(c), 1);
            auto sum = graphlet_pol(terms);
            std::string line = "ia" + lit(true, p, t) + lit(true, q, u);
            for (auto z : zs)
                line += lit(false, x, int(z));
            cx = _proof->emit_proof_line(line + " >= 1 : " + std::to_string(sum) + " ;");
        }
        outer_terms.emplace_back(std::to_string(cx), gx);
        outer_g += gx;
        for (auto z : zs)
            outer_m[int(z)] = std::max(outer_m[int(z)], gx);
    }
    long msum = 0;
    for (auto & [z, mz] : outer_m) {
        outer_terms.emplace_back(_proof->injectivity_label(z), mz);
        msum += mz;
    }
    if (outer_g <= msum)
        throw ProofError{"Oops, there's a bug: graphlet outer pigeonhole does not close"};
    auto sum = graphlet_pol(outer_terms);
    return _proof->emit_proof_line("ia" + lit(true, p, t) + lit(true, q, u) + " >= 1 : " + std::to_string(sum) + " ;");
}

auto HomomorphismProofs::emit_graphlet_row(const shared_ptr<GraphletProofData> & data, int g, int p, int q, int t) -> void
{
    auto lit = [&](bool neg, int v, int w) { return std::string{neg ? " 1 ~x" : " 1 x"} + _proof->variable_name(v, w); };
    auto adj = [&](int v, int img, int y) { return _adjacency.labels.at(std::tuple<long, long, long, long>{0, v, y, img}); };

    std::string tidied_up = "1 ~x" + _proof->variable_name(p, t);
    for (auto u : data->tgt_row[t])
        tidied_up += lit(false, q, int(u));
    tidied_up += " >= 1 :";
    if (auto cached = _proof->cached_proof_line(tidied_up)) {
        _adjacency.labels.emplace(std::tuple<long, long, long, long>{g, p, q, t}, *cached);
        return;
    }

    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] + " in graphlet graph " +
        std::to_string(g) + " so " + _pattern_names[q] + " maps to one of...");
    int scratch = _proof->active_level() + 1;
    _proof->emit_proof_directive("setlvl " + std::to_string(scratch) + ";");

    // q's region around t: p -> t confines a b to the union of the neighbourhoods of `from`, and
    // so b's neighbour c to the union of theirs
    auto hop = [&](const std::string & clause, const SVOBitset & from, int b, int c) -> std::pair<std::string, SVOBitset> {
        std::vector<std::pair<std::string, long>> terms{{clause, 1}};
        SVOBitset to(data->n_t, 0);
        for (auto w : from) {
            terms.emplace_back(adj(b, int(w), c), 1);
            to |= data->tgt[w];
        }
        auto sum = graphlet_pol(terms);
        std::string line = "ia" + lit(true, p, t);
        for (auto w : to)
            line += lit(false, c, int(w));
        return {std::to_string(_proof->emit_proof_line(line + " >= 1 : " + std::to_string(sum) + " ;")), to};
    };

    std::string region_clause;
    SVOBitset region(data->n_t, 0);
    auto common = data->pat[p];
    common &= data->pat[q];
    if (data->pat[p].test(q)) {
        region_clause = adj(p, t, q);
        region = data->tgt[t];
    }
    else if (common.any()) {
        int b = int(*common.begin());
        std::tie(region_clause, region) = hop(adj(p, t, b), data->tgt[t], b, q);
    }
    else {
        int a = -1, b = -1;
        for (auto aa : data->pat[p]) {
            auto bs = data->pat[aa];
            bs &= data->pat[q];
            if (bs.any()) {
                a = int(aa), b = int(*bs.begin());
                break;
            }
        }
        if (a == -1)
            throw ProofError{"Oops, there's a bug: graphlet pair more than three apart"};
        auto [c2, r2] = hop(adj(p, t, a), data->tgt[t], a, b);
        std::tie(region_clause, region) = hop(c2, r2, b, q);
    }

    std::vector<std::pair<std::string, long>> terms{{region_clause, 1}};
    for (auto u : region) {
        if (int(u) == t)
            terms.emplace_back(_proof->injectivity_label(t), 1);
        else if (! data->tgt_row[t].test(u))
            terms.emplace_back(std::to_string(graphlet_lemma(*data, p, q, t, int(u))), 1);
    }
    auto sum = graphlet_pol(terms);

    _proof->emit_proof_directive("setlvl 0;");
    std::string adj_label = "@g" + std::to_string(g) + "adj" + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    _proof->emit_proof_line(adj_label + " ia " + tidied_up + " " + std::to_string(sum) + " ;");
    _adjacency.labels.emplace(std::tuple<long, long, long, long>{g, p, q, t}, adj_label);
    _proof->cache_proof_line(tidied_up, adj_label);
    _proof->wipe_level(scratch);
}
