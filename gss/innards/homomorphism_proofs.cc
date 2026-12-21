#include <gss/clique.hh>
#include <gss/innards/graph_traits.hh>
#include <gss/innards/homomorphism_proofs.hh>

#include <algorithm>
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

    pol += " s ;";
    auto sum_line = _proof->emit_proof_line(pol);

    _proof->emit_proof_line("ia 1 ~x" + _proof->variable_name(p, t) + " >= 1 : " + std::to_string(sum_line) + " ;");
    auto ia_line = _proof->current_proof_line();
    _eliminations.emplace(std::pair{p, t}, ia_line);

    _proof->emit_proof_directive("del id " + std::to_string(ia_line - 1) + " ;");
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

    pol += " s ;";
    auto sum_line = _proof->emit_proof_line(pol);

    _proof->emit_proof_line("ia 1 ~x" + _proof->variable_name(p, t) + " >= 1 : " + std::to_string(sum_line) + " ;");
    auto ia_line = _proof->current_proof_line();

    _proof->emit_proof_directive("del id " + std::to_string(ia_line - 1) + " ;");
}

auto HomomorphismProofs::emit_adjacency_constraint(int p, int q, int t, const std::vector<int> & permitted) -> void
{
    std::string adj_label = "@adj" + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : permitted)
        line += " 1 x" + _proof->variable_name(q, u);
    line += " >= 1 ;";
    _proof->emit_model_constraint(line);
    _model_adjacency_labels.emplace_back(p, t, q, adj_label);

    auto & adjacency = _adjacency;
    adjacency.labels.emplace(std::tuple<long, long, long, long>{0, p, q, t}, adj_label);
    adjacency.permitted.emplace(std::tuple<long, long, long, long>{0, p, q, t},
        std::vector<long>(permitted.begin(), permitted.end()));
}

auto HomomorphismProofs::emit_exact_path_graph(int g, int p, int q, const std::vector<int> & between_p_and_q,
    int t, const std::vector<int> & n_t, const std::vector<std::pair<int, std::vector<int>>> & two_away_from_t,
    const std::vector<int> & d_n_t) -> void
{
    auto & adjacency = _adjacency;

    // tidy up to get what we wanted. do this first so we can check for duplicates
    std::string tidied_up = "1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d_n_t)
        if (u != t)
            tidied_up += " 1 x" + _proof->variable_name(q, u);
    tidied_up += " >= 1 :";

    if (auto cached = _proof->cached_proof_line(tidied_up)) {
        adjacency.labels.emplace(std::tuple<long, long, long, long>{g, p, q, t}, *cached);
        return;
    }

    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] +
        " in G^[" + std::to_string(g) + "x2] so " + _pattern_names[q] + " maps to one of...");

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
        pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{0, p, b, t});
        if (! first)
            pol += " s +";
        first = false;
    }
    for (auto & b : between_p_and_q)
        for (auto & w : n_t)
            // due to loops or labels, it might not be possible to map to w
            if (adjacency.labels.contains(std::tuple<long, long, long, long>{0, b, q, w}))
                pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{0, b, q, w}) + " +";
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
    // injectivity on t; under local injectivity p and q share a common neighbour b (that is
    // what between_p_and_q holds), so the neighbourhood-injectivity of b forbids them both
    // mapping to t. Either way the constraint cancels the "q maps to t" term.
    {
        const std::string & inj = is_locally_injective()
            ? locally_injective_label(between_p_and_q.front(), t)
            : _proof->injectivity_label(t);
        _proof->emit_proof_line("pol " + std::to_string(_proof->current_proof_line()) + " " + inj + " + s ;");
    }

    // and cancel out stray extras from injectivity
    {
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
        if ((u.first == t) || (std::find(d_n_t.begin(), d_n_t.end(), u.first) != d_n_t.end()))
            continue;

        std::string pol2 = "pol";
        bool first2 = true;
        for (auto & b : between_p_and_q) {
            pol2 += " " + adjacency.labels.at(std::tuple<long, long, long, long>{0, p, b, t});
            if (! first2)
                pol2 += " +";
            first2 = false;
            pol2 += " " + adjacency.labels.at(std::tuple<long, long, long, long>{0, q, b, u.first}) + " +";
            pol2 += " " + _proof->at_most_one_value_label(b) + " +";
        }
        // the between-vertices must map to distinct common neighbours of t and u (the z's):
        // global injectivity on each z, or under local injectivity the neighbourhood-
        // injectivity of p (the between-vertices are all neighbours of p) -- the same pigeonhole.
        for (auto & z : u.second)
            pol2 += " " + (is_locally_injective() ? locally_injective_label(p, z) : _proof->injectivity_label(z)) + " +";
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
    std::string adj_label = "@g" + std::to_string(g) + "adj" + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    _proof->emit_proof_line(adj_label + " ia " + tidied_up + " " + std::to_string(_proof->current_proof_line()) + " ;");
    adjacency.labels.emplace(std::tuple<long, long, long, long>{g, p, q, t}, adj_label);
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
            const auto & n_t_row = graphs.target_graph_rows[t * max_graphs + 0];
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
            if (elide_subsumed) {
                covered.emplace(p, q);
                emit_for = {emit_for.back()};
                // remember which slot's constraint we kept, so a degree/NDS check on a lower
                // (elided) exact-path graph or on distance3 can weaken from it on demand.
                _kept_supplemental_slot[pair{int(p), int(q)}] = emit_for.front().second;
            }

            for (auto & [g, slot] : emit_for) {
                auto n_p_q = graphs.pattern_graph_rows[p * max_graphs + 0];
                n_p_q &= graphs.pattern_graph_rows[q * max_graphs + 0];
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
                }
            }
        }
    }

    return covered;
}

auto HomomorphismProofs::emit_distance3_graph_distance_1(int g, int p, int q, int t,
    const std::vector<int> & d3_from_t) -> void
{
    auto & adjacency = _adjacency;
    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] +
        " in G^3 so by adjacency, " + _pattern_names[q] + " maps to one of...");

    // single-line derivation: emit the @label at the top level so it persists across search
    // backtracking (the caller restores the active level for the batch).
    _proof->emit_proof_directive("setlvl 0;");
    std::string adj_label = "@d3adj" + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " ia 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d3_from_t)
        line += " 1 x" + _proof->variable_name(q, u);
    line += " >= 1 : " + adjacency.labels.at(std::tuple<long, long, long, long>{0, p, q, t}) + " ;";
    _proof->emit_proof_line(line);

    adjacency.labels.emplace(std::tuple<long, long, long, long>{g, p, q, t}, adj_label);
}

auto HomomorphismProofs::emit_distance3_graph_distance_2(int g, int p, int q, int path1, int t,
    const std::vector<int> & d1_from_t, const std::vector<int> & d2_from_t,
    const std::vector<int> & d3_from_t) -> void
{
    auto & adjacency = _adjacency;
    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] +
        " in G^3 so using vertex " + _pattern_names[path1] + ", " + _pattern_names[q] + " maps to one of...");

    // scratch one level above the search (see emit_exact_path_graph).
    int scratch = _proof->active_level() + 1;
    _proof->emit_proof_directive("setlvl " + std::to_string(scratch) + ";");

    // if p maps to t then the first thing on the path from p to q has to go to one of, so the
    // second thing on the path from p to q has to go to one of...
    std::string pol = "pol " + adjacency.labels.at(std::tuple<long, long, long, long>{0, p, path1, t});
    for (auto & u : d1_from_t)
        pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{0, path1, q, u}) + " +";
    pol += " ;";
    _proof->emit_proof_line(pol);

    // tidy up
    std::string ia = "ia 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d2_from_t)
        ia += " 1 x" + _proof->variable_name(q, u);
    ia += " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
    _proof->emit_proof_line(ia);

    _proof->emit_proof_directive("setlvl 0;");

    std::string adj_label = "@d3adj" + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " ia 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d3_from_t)
        line += " 1 x" + _proof->variable_name(q, u);
    line += " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
    _proof->emit_proof_line(line);

    adjacency.labels.emplace(std::tuple<long, long, long, long>{g, p, q, t}, adj_label);
    // self-clean the scratch (lazy ordering means we can't rely on a later supplemental's
    // wiplvl); the @label is at level 0, and the caller restores the search's active level.
    _proof->wipe_level(scratch);
}

auto HomomorphismProofs::emit_distance3_graph(int g, int p, int q, int path1, int path2, int t,
    const std::vector<int> & d1_from_t, const std::vector<int> & d2_from_t,
    const std::vector<int> & d3_from_t) -> void
{
    auto & adjacency = _adjacency;
    _proof->emit_proof_directive("% adjacency " + _pattern_names[p] + " maps to " + _target_names[t] +
        " in G^3 so using path " + _pattern_names[path1] + " -- " + _pattern_names[path2] + ", " +
        _pattern_names[q] + " maps to one of...");

    // scratch one level above the search (see emit_exact_path_graph).
    int scratch = _proof->active_level() + 1;
    _proof->emit_proof_directive("setlvl " + std::to_string(scratch) + ";");

    // if p maps to t then the first thing on the path from p to q has to go to one of, so the
    // second thing on the path from p to q has to go to one of...
    std::string pol = "pol " + adjacency.labels.at(std::tuple<long, long, long, long>{0, p, path1, t});
    for (auto & u : d1_from_t)
        pol += " " + adjacency.labels.at(std::tuple<long, long, long, long>{0, path1, path2, u}) + " +";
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
        pol2 += " " + adjacency.labels.at(std::tuple<long, long, long, long>{0, path2, q, u}) + " s +";
    pol2 += " ;";
    _proof->emit_proof_line(pol2);

    _proof->emit_proof_directive("setlvl 0;");

    std::string adj_label = "@d3adj" + _pattern_names[p] + "_" + _target_names[t] + "_" + _pattern_names[q];
    std::string line = adj_label + " ia 1 ~x" + _proof->variable_name(p, t);
    for (auto & u : d3_from_t)
        line += " 1 x" + _proof->variable_name(q, u);
    line += " >= 1 : " + std::to_string(_proof->current_proof_line()) + " ;";
    _proof->emit_proof_line(line);

    adjacency.labels.emplace(std::tuple<long, long, long, long>{g, p, q, t}, adj_label);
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
            // (strongest) constraint -- record the slot for on-demand weakening if needed.
            _kept_supplemental_slot[pair{int(p), int(q)}] = slot;

            bool actually_adjacent = false;
            optional<int> path_from_p_to_q_1 = nullopt, path_from_p_to_q_2 = nullopt;

            auto n_p = graphs.pattern_graph_rows[p * max_graphs + 0];

            // are they actually distance 1 apart?
            if (n_p.test(q))
                actually_adjacent = true;
            else {
                auto n_q = graphs.pattern_graph_rows[q * max_graphs + 0];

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

        _proof->prepare_hom_clique_proof(pattern_vertex(p), target_vertex(tt), decide_size);

        InputGraph gv(count, false, false);
        for (unsigned f = 0; f < target_size; ++f)
            if (include[f] != -1)
                for (unsigned t = 0; t < target_size; ++t) {
                    if (f != t && include[t] != -1) {
                        if (graphs.target_graph_rows[f * max_graphs + g].test(t))
                            gv.add_edge(include[f], include[t]);
                        else if (f < t)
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

auto HomomorphismProofs::model_adjacency_permitted(int p, int q, int t) const -> const std::vector<long> &
{
    return _adjacency.permitted.at(std::tuple<long, long, long, long>{0, p, q, t});
}

auto HomomorphismProofs::model_adjacency_labels() const -> const std::vector<std::tuple<int, int, int, std::string>> &
{
    return _model_adjacency_labels;
}
