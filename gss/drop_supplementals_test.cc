#include <gss/formats/input_graph.hh>
#include <gss/homomorphism.hh>

#include <gss/configuration.hh>

#include <catch2/catch_test_macros.hpp>

#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace gss;

using std::make_shared;
using std::make_unique;
using std::pair;
using std::string;
using std::stringstream;
using std::vector;

using std::chrono::operator""s;

// A supplemental graph that can remove nothing the others would not is dropped once it is
// built, and an exact-path graph that the pattern alone shows to be useless is never
// allocated (HomomorphismModel::_drop_useless_supplementals). These pin down which graphs
// each rule drops on small instances, and check that the count is what it is with no
// supplemental graphs at all. The proofs for the same instances are checked by the
// proof_drop_* tests in src/CMakeLists.txt.

namespace
{
    auto make_params() -> HomomorphismParams
    {
        HomomorphismParams params;
        params.timeout = make_shared<Timeout>(0s);
        params.restarts_schedule = make_unique<NoRestartsSchedule>();
        params.count_solutions = true;
        params.clique_detection = false;
        return params;
    }

    auto make_graph(int size, const vector<pair<int, int>> & edges) -> InputGraph
    {
        InputGraph graph{size, false, false};
        for (auto & [a, b] : edges)
            graph.add_edge(a, b);
        return graph;
    }

    auto cycle4() -> InputGraph
    {
        return make_graph(4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}});
    }

    auto path4() -> InputGraph
    {
        return make_graph(4, {{0, 1}, {1, 2}, {2, 3}});
    }

    auto complete(int n) -> InputGraph
    {
        vector<pair<int, int>> edges;
        for (int a = 0; a < n; ++a)
            for (int b = a + 1; b < n; ++b)
                edges.emplace_back(a, b);
        return make_graph(n, edges);
    }

    // vertices r * 3 + c
    auto grid3x3() -> InputGraph
    {
        vector<pair<int, int>> edges;
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) {
                if (c < 2)
                    edges.emplace_back(r * 3 + c, r * 3 + c + 1);
                if (r < 2)
                    edges.emplace_back(r * 3 + c, r * 3 + c + 3);
            }
        return make_graph(9, edges);
    }

    auto stat(const HomomorphismResult & result, const string & key) -> string
    {
        for (auto & line : result.extra_stats)
            if (line.starts_with(key + " = "))
                return line.substr(key.size() + 3);
            else if (line == key + " =")
                return "";
        FAIL("no " << key << " statistic");
        return "";
    }

    auto words(const string & s) -> vector<string>
    {
        vector<string> result;
        stringstream ss{s};
        for (string w; ss >> w;)
            result.push_back(w);
        return result;
    }

    // Solve with the given params, and with no supplemental graphs; check that the counts
    // agree, and return the dropped and the built graphs.
    auto dropped_and_built(const InputGraph & pattern, const InputGraph & target, const HomomorphismParams & params,
        int expected_count) -> pair<vector<string>, vector<string>>
    {
        auto result = solve_homomorphism_problem(pattern, target, params);
        CHECK(result.solution_count == expected_count);

        auto without = make_params();
        without.induced = params.induced;
        without.injectivity = params.injectivity;
        without.no_supplementals = true;
        CHECK(solve_homomorphism_problem(pattern, target, without).solution_count == expected_count);

        return {words(stat(result, "supplemental_graphs_dropped")), words(stat(result, "supplemental_graph_names"))};
    }
}

TEST_CASE("a dominated exact-path graph is dropped")
{
    // In a 4-cycle, opposite vertices have two common neighbours and the others none, so
    // exact-path graphs 1 and 2 have the same pattern side. In the grid, exact-path graph 1
    // relates more pairs than graph 2 does, so graph 2 removes everything graph 1 would.
    // No pair has three common neighbours, so graphs 3 and 4 are never allocated.
    auto [dropped, built] = dropped_and_built(cycle4(), grid3x3(), make_params(), 32);
    CHECK(dropped == vector<string>{"exact_path_1", "exact_path_3", "exact_path_4"});
    CHECK(built == vector<string>{"original", "exact_path_1", "exact_path_2"});
}

TEST_CASE("an exact-path graph whose target side is complete is dropped")
{
    // Every pair of distinct vertices of K5 has a common neighbour, and every vertex has a
    // neighbour, so exact-path graph 1's target side is complete. No two vertices of a
    // path have two common neighbours.
    auto [dropped, built] = dropped_and_built(path4(), complete(5), make_params(), 120);
    CHECK(dropped == vector<string>{"exact_path_1", "exact_path_2", "exact_path_3", "exact_path_4"});
    CHECK(built == vector<string>{"original", "exact_path_1"});
}

TEST_CASE("the complete target side rule is only used with full injectivity")
{
    // Locally injective, the solver keeps a graph whose target side is complete, because
    // the rule is stated for full injectivity, under which no supplemental degree can exceed
    // the target's size. (It is conservative: locally injective, the supplemental degrees
    // are not checked, and a complete row restricts nothing.) Images of 0, 1, 2 distinct,
    // and 3's differs from 1's and 2's.
    auto params = make_params();
    params.injectivity = Injectivity::LocallyInjective;
    auto [dropped, built] = dropped_and_built(path4(), complete(5), params, 5 * 4 * 3 * 3);
    CHECK(dropped == vector<string>{"exact_path_2", "exact_path_3", "exact_path_4"});
    CHECK(built == vector<string>{"original", "exact_path_1"});
}

TEST_CASE("a pattern with no common neighbours allocates no exact-path graphs")
{
    auto [dropped, built] = dropped_and_built(make_graph(4, {{0, 1}, {2, 3}}), complete(5), make_params(), 120);
    CHECK(dropped == vector<string>{"exact_path_1", "exact_path_2", "exact_path_3", "exact_path_4"});
    CHECK(built == vector<string>{"original"});
}

TEST_CASE("nothing is dropped when degrees must match exactly")
{
    // An induced mapping between graphs of the same size is a bijection, so the degree
    // checks demand equality, and a dominated or empty graph can then remove a value.
    auto params = make_params();
    params.induced = true;
    auto [dropped, built] = dropped_and_built(cycle4(), cycle4(), params, 8);
    CHECK(dropped.empty());
    CHECK(built == vector<string>{"original", "exact_path_1", "exact_path_2", "exact_path_3", "exact_path_4"});
}

TEST_CASE("dropping supplemental graphs with loops")
{
    // A loop on a pattern vertex has to go to a target loop; the loops play no part in the
    // supplemental graphs, which are built with them stripped.
    auto pattern = cycle4();
    pattern.add_edge(0, 0);
    auto target = grid3x3();
    target.add_edge(4, 4);
    target.add_edge(0, 0);

    // Pattern vertex 0 goes to the centre, in any of four squares, or to the corner, in one,
    // with two orientations each.
    auto [dropped, built] = dropped_and_built(pattern, target, make_params(), 10);
    CHECK(dropped == vector<string>{"exact_path_1", "exact_path_3", "exact_path_4"});
    CHECK(built == vector<string>{"original", "exact_path_1", "exact_path_2"});
}
