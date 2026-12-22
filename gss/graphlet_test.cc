#include <gss/formats/input_graph.hh>
#include <gss/homomorphism.hh>

#include <gss/configuration.hh>

#include <catch2/catch_test_macros.hpp>

#include <memory>
#include <random>
#include <string>
#include <vector>

using namespace gss;

using std::make_shared;
using std::make_unique;
using std::mt19937;
using std::string;
using std::uniform_real_distribution;
using std::vector;

using std::chrono::operator""s;

// Graphlet supplemental graphs (dev_docs/graphlet-supplementals.md). They are sound filters
// derived from the instance, so they may prune but must never change which mappings exist.
// Proofs are checked by test-instances/graphlet_proof_sweep.bash instead.

namespace
{
    const vector<string> relations{"path3_E", "path3_N", "triangle_E", "star4_E", "star4_N", "path4_E", "path4_N",
        "paw_E", "paw_N", "cycle4_E", "cycle4_N", "diamond_E", "diamond_N", "K4_E"};

    auto make_params() -> HomomorphismParams
    {
        HomomorphismParams params;
        params.timeout = make_shared<Timeout>(0s);
        params.restarts_schedule = make_unique<NoRestartsSchedule>();
        params.count_solutions = true;
        return params;
    }

    auto random_graph(mt19937 & rng, int n, double density, double loops, bool directed = false) -> InputGraph
    {
        InputGraph g{n, false, false, directed};
        uniform_real_distribution<double> coin(0.0, 1.0);
        for (int v = 0; v < n; ++v) {
            for (int w = directed ? 0 : v + 1; w < n; ++w)
                if (v != w && coin(rng) < density) {
                    if (directed)
                        g.add_directed_edge(v, w, "");
                    else
                        g.add_edge(v, w);
                }
            if (coin(rng) < loops)
                g.add_edge(v, v);
        }
        return g;
    }

    auto stat(const HomomorphismResult & result, const string & key) -> string
    {
        for (auto & line : result.extra_stats)
            if (line.starts_with(key + " = "))
                return line.substr(key.size() + 3);
        return "";
    }

    auto built(const HomomorphismResult & result) -> bool
    {
        return stat(result, "supplemental_graph_names").find("graphlet_") != string::npos &&
            stat(result, "supplemental_graph_names").find("graphlet_none") == string::npos;
    }
}

TEST_CASE("every graphlet graph preserves the solution count")
{
    // loopless and loopy, plain and induced: loops and the induced mode are where supplemental
    // graph bugs have lived before
    unsigned runs = 0, built_runs = 0;
    for (unsigned seed = 1; seed <= 16; ++seed) {
        mt19937 rng{seed};
        double loops = seed % 2 ? 0.0 : 0.3;
        auto pattern = random_graph(rng, 5 + seed % 3, 0.55, loops);
        auto target = random_graph(rng, 9 + seed % 4, 0.45, loops);
        for (bool induced : {false, true}) {
            auto base_params = make_params();
            base_params.induced = induced;
            auto base = solve_homomorphism_problem(pattern, target, base_params).solution_count;
            for (auto & relation : relations)
                for (unsigned c : {1u, 2u}) {
                    auto params = make_params();
                    params.induced = induced;
                    params.graphlet_graphs.push_back(relation + "_c" + std::to_string(c));
                    auto result = solve_homomorphism_problem(pattern, target, params);
                    INFO("seed " << seed << " induced " << induced << " " << params.graphlet_graphs.front());
                    CHECK(result.solution_count == base);
                    ++runs;
                    if (built(result))
                        ++built_runs;
                }
        }
    }
    // the check above means nothing if the graphs were never built
    CHECK(built_runs * 2 > runs);
}

TEST_CASE("sampled graphlet selection preserves the solution count")
{
    for (unsigned seed = 1; seed <= 24; ++seed) {
        mt19937 rng{seed + 100};
        double loops = seed % 2 ? 0.0 : 0.3;
        auto pattern = random_graph(rng, 6 + seed % 4, 0.5, loops);
        auto target = random_graph(rng, 12 + seed % 6, 0.4, loops);
        for (bool induced : {false, true}) {
            auto params = make_params();
            params.induced = induced;
            auto base = solve_homomorphism_problem(pattern, target, params).solution_count;
            params.graphlets = true;
            params.graphlet_samples = 4; // fewer than there are vertices, so sampling happens
            auto result = solve_homomorphism_problem(pattern, target, params);
            INFO("seed " << seed << " induced " << induced << " selected " << stat(result, "graphlet_selected"));
            CHECK(! stat(result, "graphlet_selected").empty());
            CHECK(result.solution_count == base);
        }
    }
}

TEST_CASE("graphlet graphs are refused where they are not preserved")
{
    mt19937 rng{7};
    auto pattern = random_graph(rng, 5, 0.6, 0.0);
    auto target = random_graph(rng, 8, 0.5, 0.0);
    auto directed_pattern = random_graph(rng, 5, 0.4, 0.0, true);
    auto directed_target = random_graph(rng, 8, 0.3, 0.0, true);

    auto named = [](HomomorphismParams params) {
        params.graphlet_graphs.push_back("paw_E_c1");
        return params;
    };

    SECTION("not fully injective")
    {
        for (auto injectivity : {Injectivity::NonInjective, Injectivity::LocallyInjective}) {
            auto params = named(make_params());
            params.injectivity = injectivity;
            CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
        }
    }

    SECTION("directed, on either side")
    {
        CHECK_THROWS_AS(solve_homomorphism_problem(directed_pattern, target, named(make_params())), UnsupportedConfiguration);
        CHECK_THROWS_AS(solve_homomorphism_problem(pattern, directed_target, named(make_params())), UnsupportedConfiguration);
    }

    SECTION("no supplementals")
    {
        auto params = named(make_params());
        params.no_supplementals = true;
        CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
    }

    SECTION("sampled selection is skipped instead, and the count is unchanged")
    {
        auto base = solve_homomorphism_problem(directed_pattern, directed_target, make_params()).solution_count;
        auto params = make_params();
        params.graphlets = true;
        auto result = solve_homomorphism_problem(directed_pattern, directed_target, params);
        CHECK(stat(result, "graphlet_selected").empty());
        CHECK(result.solution_count == base);

        auto li = make_params();
        li.injectivity = Injectivity::LocallyInjective;
        auto li_base = solve_homomorphism_problem(pattern, target, li).solution_count;
        li.graphlets = true;
        auto li_result = solve_homomorphism_problem(pattern, target, li);
        CHECK(stat(li_result, "graphlet_selected").empty());
        CHECK(li_result.solution_count == li_base);
    }
}

TEST_CASE("bad graphlet graph names are refused")
{
    mt19937 rng{3};
    auto pattern = random_graph(rng, 4, 0.6, 0.0);
    auto target = random_graph(rng, 6, 0.5, 0.0);
    for (string name : {"paw_X_c1", "hexagon_E_c1", "paw_E_c0", "paw_E", "paw_E_c", "paw_E_cx", "triangle_E_c-1", "pawE_c1", ""}) {
        auto params = make_params();
        params.graphlet_graphs.push_back(name);
        INFO(name);
        CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
    }
}
