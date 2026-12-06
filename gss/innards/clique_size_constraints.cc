#include <gss/clique.hh>
#include <gss/innards/clique_size_constraints.hh>
#include <gss/innards/homomorphism_proofs.hh>
#include <gss/innards/homomorphism_traits.hh>

#include <chrono>
#include <memory>
#include <optional>
#include <string>
#include <vector>

using namespace gss;
using namespace gss::innards;

using std::make_unique;
using std::max;
using std::nullopt;
using std::optional;
using std::shared_ptr;
using std::to_string;
using std::vector;

using std::chrono::duration_cast;
using std::chrono::milliseconds;
using std::chrono::steady_clock;

namespace
{
    auto find_clique(
        const shared_ptr<Timeout> & timeout,
        unsigned size,
        const vector<SVOBitset> & rows,
        unsigned g,
        unsigned max_graphs,
        unsigned v,
        optional<int> largest_if_target,
        bool symmetric_rows,
        vector<int> & best_knowns,
        std::list<std::string> & build_times,
        std::list<std::string> & solve_times,
        std::list<std::string> & find_nodes,
        std::list<std::string> & prove_nodes) -> int
    {
        if (largest_if_target && (best_knowns[v] >= *largest_if_target))
            return best_knowns[v];

        // For a target vertex we only need to know whether there is a clique as large as the
        // largest pattern clique, so when the rows are symmetric, first try to find one
        // greedily in v's neighbourhood using the rows directly. Any clique found is a lower
        // bound on what the exact search below would find, and the exact search stops as soon
        // as it reaches this size too, so the answer is unchanged when this succeeds; when it
        // fails we fall through to the exact search.
        if (largest_if_target && symmetric_rows) {
            int needed = *largest_if_target;
            vector<unsigned> members;
            SVOBitset candidates = rows[v * max_graphs + g];
            candidates.reset(v);
            while (int(members.size()) + 1 < needed && candidates.any()) {
                // take the candidate leaving the most candidates behind
                unsigned best = 0;
                long best_count = -1;
                auto c = candidates;
                for (auto u = c.find_first(); u != decltype(c)::npos; u = c.find_first()) {
                    c.reset(u);
                    auto left = candidates;
                    left &= rows[u * max_graphs + g];
                    left.reset(u);
                    long count = long(left.count());
                    if (count > best_count) {
                        best_count = count;
                        best = u;
                    }
                }
                members.push_back(best);
                candidates &= rows[best * max_graphs + g];
                candidates.reset(best);
            }

            if (int(members.size()) + 1 >= needed) {
                int found = int(members.size()) + 1;
                best_knowns[v] = max<int>(best_knowns[v], found);
                for (auto & w : members)
                    best_knowns[w] = max<int>(best_knowns[w], found);
                return found;
            }
        }

        auto start_time = steady_clock::now();

        CliqueParams params;
        params.timeout = timeout;
        params.start_time = steady_clock::now();
        params.decide = nullopt;
        params.restarts_schedule = make_unique<NoRestartsSchedule>();
        if (largest_if_target)
            params.stop_after_finding = *largest_if_target - 1;

        vector<int> invinclude;
        std::optional<InputGraph> gv;
        if (symmetric_rows) {
            // the same graph as below, vertices and edges in the same order, but found by
            // walking v's row rather than testing every vertex of the graph, which made
            // filling in every target vertex quadratic in the size of the target
            SVOBitset nv = rows[v * max_graphs + g];
            nv.reset(v);
            static thread_local vector<int> include;
            if (include.size() < size)
                include.resize(size, -1);
            for (auto w = nv.find_first(); w != decltype(nv)::npos; w = nv.find_first()) {
                nv.reset(w);
                include[w] = int(invinclude.size());
                invinclude.push_back(int(w));
            }
            gv.emplace(int(invinclude.size()), false, false);
            for (int fi = 0; fi < int(invinclude.size()); ++fi) {
                unsigned f = unsigned(invinclude[fi]);
                auto nf = rows[f * max_graphs + g];
                for (auto t = nf.find_first(); t != decltype(nf)::npos; t = nf.find_first()) {
                    nf.reset(t);
                    if (f != t && include[t] != -1)
                        gv->add_edge(fi, include[t]);
                }
            }
            for (auto w : invinclude)
                include[w] = -1;
        }
        else {
            vector<int> include(size, -1);
            invinclude.resize(size, 0);
            int count = 0;
            for (unsigned w = 0; w < size; ++w)
                if (w != v && rows[w * max_graphs + g].test(v)) {
                    include[w] = count;
                    invinclude[count] = w;
                    ++count;
                }

            gv.emplace(count, false, false);
            for (unsigned f = 0; f < size; ++f)
                if (include[f] != -1)
                    for (unsigned t = 0; t < size; ++t)
                        if (f != t && include[t] != -1 && rows[f * max_graphs + g].test(t))
                            gv->add_edge(include[f], include[t]);
        }

        build_times.push_back(to_string(duration_cast<milliseconds>(steady_clock::now() - start_time).count()));

        start_time = steady_clock::now();

        auto result = solve_clique_problem(*gv, params);

        solve_times.push_back(to_string(duration_cast<milliseconds>(steady_clock::now() - start_time).count()));
        find_nodes.push_back(to_string(result.find_nodes));
        prove_nodes.push_back(to_string(result.prove_nodes));

        best_knowns[v] = max<int>(best_knowns[v], result.clique.size() + 1);
        for (auto & w : result.clique)
            best_knowns[invinclude[w]] = max<int>(best_knowns[invinclude[w]], result.clique.size() + 1);

        return result.clique.size() + 1;
    }

    auto build_pattern_clique_sizes(CliqueSizeData & data, const ProcessedGraphsData & graphs,
        unsigned max_graphs, unsigned pattern_size, const shared_ptr<Timeout> & timeout) -> void
    {
        for (unsigned g = 0; g < data.max_graphs_for_clique_size_constraints; ++g) {
            for (unsigned v = 0; v < pattern_size; ++v) {
                auto c = find_clique(timeout, pattern_size, graphs.pattern_graph_rows, g, max_graphs, v, nullopt, false,
                    data.pattern_cliques_best_knowns[g], data.pattern_cliques_build_times, data.pattern_cliques_solve_times,
                    data.pattern_cliques_solve_find_nodes, data.pattern_cliques_solve_prove_nodes);
                data.pattern_cliques_sizes[g][v] = c;
                data.largest_pattern_clique[g] = max(data.largest_pattern_clique[g], c);
            }
            data.has_pattern_cliques_sizes = true;
        }
    }

    auto build_target_clique_size(CliqueSizeData & data, const ProcessedGraphsData & graphs,
        unsigned max_graphs, unsigned target_size, const shared_ptr<Timeout> & timeout, int v) -> void
    {
        if (0 == data.target_cliques_sizes[0][v])
            for (unsigned g = 0; g < data.max_graphs_for_clique_size_constraints; ++g) {
                data.target_cliques_sizes[g][v] = find_clique(timeout, target_size, graphs.target_graph_rows, g, max_graphs, v,
                    data.largest_pattern_clique[g], ! graphs.either_graph_directed, data.target_cliques_best_knowns[g], data.target_cliques_build_times,
                    data.target_cliques_solve_times, data.target_cliques_solve_find_nodes, data.target_cliques_solve_prove_nodes);
            }
    }
}

auto gss::innards::init_clique_size_data(CliqueSizeData & data, const HomomorphismParams & params,
    bool has_loops, unsigned max_graphs, unsigned pattern_size, unsigned target_size) -> void
{
    if (! supports_clique_size_constraints(params, has_loops))
        return;

    data.max_graphs_for_clique_size_constraints = (supports_clique_size_constraints_on_supplementals(params, has_loops) ? max_graphs : 1);
    for (unsigned g = 0; g < data.max_graphs_for_clique_size_constraints; ++g) {
        data.pattern_cliques_sizes.push_back(vector<int>(pattern_size, 0));
        data.target_cliques_sizes.push_back(vector<int>(target_size, 0));
        data.pattern_cliques_best_knowns.push_back(vector<int>(pattern_size, 0));
        data.target_cliques_best_knowns.push_back(vector<int>(target_size, 0));
    }
    data.largest_pattern_clique.resize(data.max_graphs_for_clique_size_constraints);
}

auto gss::innards::check_clique_compatibility(CliqueSizeData & data, const ProcessedGraphsData & graphs,
    unsigned max_graphs, unsigned pattern_size, unsigned target_size, const HomomorphismParams & params,
    HomomorphismProofs * proofs, int p, int t) -> bool
{
    // The same predicate init_clique_size_data() used, so that the caches this reads are
    // exactly the ones that were sized.
    if (! supports_clique_size_constraints(params, graphs.has_loops))
        return true;

    if (! data.has_pattern_cliques_sizes)
        build_pattern_clique_sizes(data, graphs, max_graphs, pattern_size, params.timeout);

    build_target_clique_size(data, graphs, max_graphs, target_size, params.timeout, t);

    for (unsigned g = 0; g < data.max_graphs_for_clique_size_constraints; ++g) {
        if (data.pattern_cliques_sizes[g][p] > data.target_cliques_sizes[g][t]) {
            if (proofs)
                proofs->prove_no_clique(graphs, max_graphs, pattern_size, target_size, params, g, p, t);
            return false;
        }
    }

    return true;
}
