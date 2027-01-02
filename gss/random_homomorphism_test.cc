#include <gss/configuration.hh>
#include <gss/formats/input_graph.hh>
#include <gss/homomorphism.hh>
#include <gss/innards/verify.hh>
#include <gss/sip_decomposer.hh>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace gss;
using namespace gss::innards;

using std::make_shared;
using std::make_unique;
using std::map;
using std::mt19937;
using std::pair;
using std::set;
using std::string;
using std::to_string;
using std::uniform_real_distribution;
using std::vector;

using std::chrono::operator""s;

namespace
{
    // The shape of instance to generate. These four axes are what gate different code paths
    // in the model and the searcher: directedness and edge labels each select a different
    // instantiation of the forward-checking template, loops turn off whole filters through
    // the traits layer, and vertex labels are filtered for at domain-initialisation time.
    //
    // A family applies the same shape to the pattern and to the target. The model is
    // directed if either graph is, but takes its label-ness from the pattern; the test of
    // mixed directedness below flips the target's directedness against the pattern's.
    struct Family
    {
        bool loops, directed, vertex_labels, edge_labels;

        [[nodiscard]] auto name() const -> string
        {
            string n = loops ? "loopy" : "loopless";
            n += directed ? " directed" : " undirected";
            if (vertex_labels)
                n += " vertex-labelled";
            if (edge_labels)
                n += " edge-labelled";
            if (! vertex_labels && ! edge_labels)
                n += " unlabelled";
            return n;
        }
    };

    auto all_families() -> vector<Family>
    {
        vector<Family> families;
        for (bool loops : {false, true})
            for (bool directed : {false, true})
                for (bool vertex_labels : {false, true})
                    for (bool edge_labels : {false, true})
                        families.push_back(Family{loops, directed, vertex_labels, edge_labels});
        return families;
    }

    // Two labels is the smallest alphabet that can both match and mismatch, and keeping it
    // that small is what makes a labelled instance interesting: with a large alphabet almost
    // every instance is unsatisfiable for the same boring reason, and the searcher's label
    // checks never have to discriminate.
    auto random_label(mt19937 & rng) -> string
    {
        return (rng() % 2) ? "x" : "y";
    }

    // A random graph of the given family. Loops and edges are generated separately because a
    // loop is the interesting case: it is an edge that carries a label like any other, but
    // one the solver keeps out of its adjacency rows.
    auto random_graph(int n, double edge_probability, double loop_probability, const Family & family, mt19937 & rng) -> InputGraph
    {
        InputGraph g{n, family.vertex_labels, family.edge_labels, family.directed};
        uniform_real_distribution<double> dist{0.0, 1.0};

        auto add = [&](int a, int b) {
            // add_edge keeps an undirected graph undirected however its edges are labelled,
            // which is the distinction #86 turned on; add_directed_edge requires the graph
            // to have been declared directed, which is why the family drives the constructor.
            if (family.directed)
                g.add_directed_edge(a, b, family.edge_labels ? random_label(rng) : "");
            else if (family.edge_labels)
                g.add_edge(a, b, random_label(rng));
            else
                g.add_edge(a, b);
        };

        for (int v = 0; v < n; ++v) {
            if (family.vertex_labels)
                g.set_vertex_label(v, random_label(rng));

            if (family.loops && dist(rng) < loop_probability)
                add(v, v);

            // undirected: each unordered pair once. directed: each ordered pair
            // independently, so that one-way arcs actually turn up rather than every edge
            // being reciprocated.
            for (int w = (family.directed ? 0 : v + 1); w < n; ++w)
                if (v != w && dist(rng) < edge_probability)
                    add(v, w);
        }

        return g;
    }

    auto describe(const InputGraph & g) -> string
    {
        string s;
        g.for_each_edge([&](int f, int t, std::string_view label) {
            s += " " + to_string(f) + (g.directed() ? ">" : "-") + to_string(t);
            if (g.has_edge_labels())
                s += ":" + string{label};
        });
        if (g.has_vertex_labels())
            for (int v = 0; v < g.size(); ++v)
                s += " " + to_string(v) + "=" + string{g.vertex_label(v)};
        return s;
    }

    // The brute-force oracle: every complete mapping pattern -> target that the solver's own
    // verifier accepts. verify_homomorphism does no search, so this is an independent
    // specification of "what counts as a solution" for these options.
    auto brute_force_solutions(const InputGraph & pattern, const InputGraph & target,
        bool injective, bool locally_injective, bool induced) -> set<map<int, int>>
    {
        set<map<int, int>> solutions;
        int np = pattern.size(), nt = target.size();
        if (np == 0 || nt == 0)
            return solutions;

        // iterate over all nt^np functions as a mixed-radix counter
        vector<int> assignment(np, 0);
        for (;;) {
            map<int, int> mapping;
            for (int i = 0; i < np; ++i)
                mapping.emplace(i, assignment[i]);

            try {
                verify_homomorphism(pattern, target, injective, locally_injective, induced, mapping);
                solutions.insert(move(mapping));
            }
            catch (const BuggySolution &) {
                // not a valid mapping for these options
            }

            int i = 0;
            for (; i < np; ++i) {
                if (++assignment[i] < nt)
                    break;
                assignment[i] = 0;
            }
            if (i == np)
                break;
        }

        return solutions;
    }

    auto make_params(Injectivity injectivity, bool induced) -> HomomorphismParams
    {
        HomomorphismParams params;
        params.timeout = make_shared<Timeout>(0s);
        params.restarts_schedule = make_unique<NoRestartsSchedule>();
        params.injectivity = injectivity;
        params.induced = induced;
        return params;
    }

    auto stat(const HomomorphismResult & result, const string & name) -> unsigned long long
    {
        for (auto & s : result.extra_stats)
            if (s.starts_with(name + " = "))
                return std::stoull(s.substr(name.size() + 3));
        return 0;
    }
}

// The oracle is exponential (nt^np), so the instances stay tiny -- but there are only a
// handful of problem-defining axes, so rather than sampling them this runs every one of them
// on every instance: three injectivity modes x induced or not, over all sixteen combinations
// of loops x directed x vertex labels x edge labels. Filtering options are *not* varied here;
// that is what the metamorphic sweep in option_sweep_test.cc is for, which needs no oracle
// and so can afford instances large enough for the filters to fire.
TEST_CASE("random instances: solver enumeration matches the brute-force oracle")
{
    // Fixed seed so failures reproduce; the family name and iteration index identify the
    // instance.
    mt19937 rng{0x5eed};

    for (auto & family : all_families()) {
        for (int iter = 0; iter < 60; ++iter) {
            int np = 1 + int(rng() % 4); // 1..4
            int nt = 1 + int(rng() % 5); // 1..5
            double pattern_density = (rng() % 100) / 100.0;
            double target_density = (rng() % 100) / 100.0;
            double loop_probability = (rng() % 3 == 0) ? 0.25 : 0.5;

            auto pattern = random_graph(np, pattern_density, loop_probability, family, rng);
            auto target = random_graph(nt, target_density, loop_probability, family, rng);

            for (auto injectivity : {Injectivity::Injective, Injectivity::LocallyInjective, Injectivity::NonInjective}) {
                for (bool induced : {false, true}) {
                    bool injective = (injectivity == Injectivity::Injective);
                    bool locally_injective = (injectivity == Injectivity::LocallyInjective);

                    auto expected = brute_force_solutions(pattern, target, injective, locally_injective, induced);

                    INFO("family " << family.name() << ", iteration " << iter
                                   << ", |pattern|=" << np << ", |target|=" << nt
                                   << ", induced=" << induced << ", injectivity=" << int(injectivity)
                                   << "\n  pattern:" << describe(pattern)
                                   << "\n  target:" << describe(target)
                                   << "\n  oracle=" << expected.size());

                    auto params = make_params(injectivity, induced);
                    params.count_solutions = true;

                    set<map<int, int>> got;
                    params.enumerate_callback = [&](const VertexToVertexMapping & mapping) {
                        got.insert(mapping);
                        return true;
                    };

                    auto result = solve_homomorphism_problem(pattern, target, params);
                    CHECK(got == expected);
                    CHECK(result.solution_count == int(expected.size()));
                    // there is no timeout, so every path must report a complete search,
                    // including the trivial pattern-bigger-than-target refutation (#104)
                    CHECK(result.complete);

                    // Staged counting must match the oracle exactly, including under the
                    // no-restarts schedule counting uses: a tiny first-round budget forces
                    // the Stage-1 -> Stage-2 transition mid-enumeration, and the
                    // restart-resumption nogoods must stop Stage 2 re-counting the solutions
                    // Stage 1 already found. (This is the regression guard for the
                    // might_have_watches fix: with the watch machinery disabled under
                    // staging, the transition posts no nogoods and Stage 2 re-explores the
                    // whole tree, inflating the count.) The distinct-set check catches a
                    // missed solution; the solution_count check catches a double-counted one.
                    set<map<int, int>> staged_got;
                    params.staged = true;
                    params.staged_first_round_backtracks = 1;
                    params.enumerate_callback = [&](const VertexToVertexMapping & mapping) {
                        staged_got.insert(mapping);
                        return true;
                    };
                    auto staged_count = solve_homomorphism_problem(pattern, target, params);
                    CHECK(staged_got == expected);
                    CHECK(staged_count.solution_count == int(expected.size()));
                    CHECK(staged_count.complete);
                    params.staged = false;

                    // Counting with restarts, at the most aggressive schedule there is: a
                    // restart after every backtrack, so nearly every resumption crosses
                    // subtrees that already held solutions. The resumption nogoods must
                    // neither re-count those solutions nor cut off any that are still to come.
                    set<map<int, int>> restarts_got;
                    long long restarts_callbacks = 0;
                    params.restarts_schedule = make_unique<GeometricRestartsSchedule>(1.0, 1.0);
                    params.enumerate_callback = [&](const VertexToVertexMapping & mapping) {
                        restarts_got.insert(mapping);
                        ++restarts_callbacks;
                        return true;
                    };
                    auto restarts_count = solve_homomorphism_problem(pattern, target, params);
                    CHECK(restarts_got == expected);
                    CHECK(restarts_callbacks == (long long)(expected.size()));
                    CHECK(restarts_count.solution_count == int(expected.size()));
                    CHECK(restarts_count.complete);
                    params.restarts_schedule = make_unique<NoRestartsSchedule>();

                    // Splitting into components counts without enumerating, and is refused
                    // for induced mappings, whose non-edges relate components, and for local
                    // injectivity, which it has no proofs for.
                    params.staged = false;
                    params.enumerate_callback = {};
                    params.split_components = ~0ull;
                    if (induced || injectivity == Injectivity::LocallyInjective)
                        CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
                    else {
                        auto split_count = solve_homomorphism_problem(pattern, target, params);
                        CHECK(split_count.solution_count == int(expected.size()));
                        CHECK(split_count.complete);

                        // Staged, the first round counts solutions until its budget runs
                        // out, and then takes them back, so whatever it found must not be
                        // counted twice or lost.
                        params.staged = true;
                        auto staged_split_count = solve_homomorphism_problem(pattern, target, params);
                        CHECK(staged_split_count.solution_count == int(expected.size()));
                        CHECK(staged_split_count.complete);
                        params.staged = false;
                    }
                    params.split_components = std::nullopt;

                    // Decision mode takes a different route through the pipeline: the
                    // pattern-bigger-than-target refutation, the target-loop shortcut and the
                    // clique reduction all conclude without searching, and each is only sound
                    // under conditions of its own (#93, #94). So it is checked against the
                    // oracle too, rather than only against counting -- satisfiability, and
                    // that whatever mapping comes back really is one of the solutions.
                    params.count_solutions = false;
                    params.enumerate_callback = {};
                    for (bool staged : {false, true}) {
                        params.staged = staged;
                        auto decision = solve_homomorphism_problem(pattern, target, params);
                        INFO("decision, staged=" << staged << ", satisfiable=" << (! decision.mapping.empty()));
                        CHECK((! decision.mapping.empty()) == (! expected.empty()));
                        CHECK((decision.mapping.empty() || expected.contains(decision.mapping)));
                    }
                }
            }
        }
    }
}

namespace
{
    // Options that change how the answer is found, and must never change what it is. Drawn at
    // random, because the point is what they do in company with the assumptions and the
    // branching lists, which the option sweep does not know about.
    auto randomise_search(HomomorphismParams & params, mt19937 & rng) -> string
    {
        string s;
        auto flag = [&](const string & name) {
            bool result = rng() % 2;
            if (result)
                s += " " + name;
            return result;
        };

        params.no_supplementals = flag("no_supplementals");
        params.no_nds = flag("no_nds");
        params.distance3 = flag("distance3");
        params.k4 = flag("k4");
        params.clique_size_constraints = flag("cliques");
        params.clique_size_constraints_on_supplementals = flag("cliques_on_supplementals");
        params.clique_detection = flag("clique_detection");
        params.value_saving = flag("value_saving");
        params.variable_ordering_heuristic = flag("domwdeg") ? VariableOrdering::DomWdeg : VariableOrdering::Dom;
        params.staged = flag("staged");
        params.staged_first_round_backtracks = 1;
        if (flag("restarts"))
            params.restarts_schedule = make_unique<GeometricRestartsSchedule>(1.0, 1.0);
        else
            params.restarts_schedule = make_unique<NoRestartsSchedule>();
        return s;
    }

    auto random_vertices(const InputGraph & g, int how_many, mt19937 & rng) -> vector<string>
    {
        vector<string> result;
        for (int i = 0; i < how_many; ++i)
            result.push_back(g.vertex_name(int(rng() % g.size())));
        return result;
    }
}

// An undirected graph is a digraph with both arcs, so an undirected pattern edge needs both
// arcs in a directed target, and an induced non-edge needs neither. The model used to take
// its directedness from the pattern alone, and then read a directed target's rows as if they
// were symmetric, finding mappings that use only one arc of an edge. Every family, with the
// target's directedness flipped, and the filtering options drawn at random.
TEST_CASE("random instances: mixed directedness matches the brute-force oracle")
{
    mt19937 rng{0xd1ec7ed};

    for (auto & family : all_families()) {
        auto target_family = family;
        target_family.directed = ! family.directed;

        for (int iter = 0; iter < 40; ++iter) {
            int np = 1 + int(rng() % 4); // 1..4
            int nt = 1 + int(rng() % 5); // 1..5
            double pattern_density = (rng() % 100) / 100.0;
            double target_density = (rng() % 100) / 100.0;
            double loop_probability = (rng() % 3 == 0) ? 0.25 : 0.5;

            auto pattern = random_graph(np, pattern_density, loop_probability, family, rng);
            auto target = random_graph(nt, target_density, loop_probability, target_family, rng);

            for (auto injectivity : {Injectivity::Injective, Injectivity::LocallyInjective, Injectivity::NonInjective}) {
                for (bool induced : {false, true}) {
                    bool injective = (injectivity == Injectivity::Injective);
                    bool locally_injective = (injectivity == Injectivity::LocallyInjective);

                    auto expected = brute_force_solutions(pattern, target, injective, locally_injective, induced);

                    auto params = make_params(injectivity, induced);
                    auto options = randomise_search(params, rng);
                    params.count_solutions = true;

                    INFO("pattern family " << family.name() << ", target family " << target_family.name()
                                           << ", iteration " << iter << ", induced=" << induced
                                           << ", injectivity=" << int(injectivity) << ", options:" << options
                                           << "\n  pattern:" << describe(pattern)
                                           << "\n  target:" << describe(target)
                                           << "\n  oracle=" << expected.size());

                    set<map<int, int>> got;
                    params.enumerate_callback = [&](const VertexToVertexMapping & mapping) {
                        got.insert(mapping);
                        return true;
                    };

                    auto result = solve_homomorphism_problem(pattern, target, params);
                    CHECK(got == expected);
                    CHECK(result.solution_count == int(expected.size()));
                    CHECK(result.complete);

                    params.count_solutions = false;
                    params.enumerate_callback = {};
                    auto decision = solve_homomorphism_problem(pattern, target, params);
                    CHECK((! decision.mapping.empty()) == (! expected.empty()));
                    CHECK((decision.mapping.empty() || expected.contains(decision.mapping)));
                }
            }
        }
    }
}

TEST_CASE("random instances: assumptions and branching lists match the brute-force oracle")
{
    mt19937 rng{0xa55};
    unsigned satisfiable = 0, cut_down = 0, emptied = 0;

    for (auto & family : all_families()) {
        for (int iter = 0; iter < 40; ++iter) {
            int np = 1 + int(rng() % 4); // 1..4
            int nt = 1 + int(rng() % 5); // 1..5
            auto pattern = random_graph(np, (rng() % 100) / 100.0, 0.3, family, rng);
            auto target = random_graph(nt, (rng() % 100) / 100.0, 0.3, family, rng);

            for (auto injectivity : {Injectivity::Injective, Injectivity::LocallyInjective, Injectivity::NonInjective})
                for (bool induced : {false, true}) {
                    auto all_solutions = brute_force_solutions(pattern, target,
                        injectivity == Injectivity::Injective, injectivity == Injectivity::LocallyInjective, induced);

                    // Up to three assumptions. Mostly taken from some solution, or nearly
                    // every instance would have none left, but not always: they may
                    // contradict the graphs, or injectivity, or one another, or repeat.
                    vector<std::pair<string, string>> assumptions;
                    string description;
                    auto expected = all_solutions;
                    auto guide = all_solutions.empty() ? map<int, int>{} : *next(all_solutions.begin(), rng() % all_solutions.size());
                    for (unsigned i = 0, i_end = rng() % 4; i < i_end; ++i) {
                        int p = int(rng() % np);
                        int t = (guide.empty() || 0 == rng() % 6) ? int(rng() % nt) : guide.at(p);
                        assumptions.emplace_back(pattern.vertex_name(p), target.vertex_name(t));
                        description += " " + to_string(p) + "=" + to_string(t);
                        erase_if(expected, [&](const auto & m) { return m.at(p) != t; });
                    }

                    satisfiable += ! expected.empty();
                    cut_down += ! expected.empty() && expected.size() < all_solutions.size();
                    emptied += expected.empty() && ! all_solutions.empty();

                    for (bool count : {true, false}) {
                        auto params = make_params(injectivity, induced);
                        auto options = randomise_search(params, rng);
                        params.assumptions = assumptions;
                        params.branch_first_on = random_vertices(pattern, rng() % 4, rng);
                        params.branch_assigning_first = random_vertices(target, rng() % 4, rng);

                        INFO("family " << family.name() << ", iteration " << iter
                                       << ", induced=" << induced << ", injectivity=" << int(injectivity)
                                       << ", count=" << count << ", options" << options
                                       << "\n  pattern:" << describe(pattern)
                                       << "\n  target:" << describe(target)
                                       << "\n  assumptions:" << description
                                       << "\n  oracle=" << expected.size());

                        if (count) {
                            params.count_solutions = true;
                            set<map<int, int>> got;
                            params.enumerate_callback = [&](const VertexToVertexMapping & mapping) {
                                got.insert(mapping);
                                return true;
                            };
                            auto result = solve_homomorphism_problem(pattern, target, params);
                            CHECK(got == expected);
                            CHECK(result.solution_count == int(expected.size()));
                            CHECK(result.complete);
                        }
                        else {
                            auto result = solve_homomorphism_problem(pattern, target, params);
                            CHECK((! result.mapping.empty()) == (! expected.empty()));
                            CHECK((result.mapping.empty() || expected.contains(result.mapping)));
                            CHECK(result.complete);
                        }
                    }
                }
        }
    }

    // the instances are only any good if the assumptions matter
    CHECK(satisfiable > 500);
    CHECK(cut_down > 500);
    CHECK(emptied > 100);
}

TEST_CASE("random instances: solutions arrive in the order the branching lists ask for")
{
    // Without restarts, branching on the listed pattern vertices first and trying the listed
    // target vertices first means that the solutions come out sorted by which listed value
    // the first listed vertex has, then the second, and so on, with each value's solutions
    // together. This is so even where propagation makes an assignment before it could be
    // branched on, because then everything below agrees about it.
    mt19937 rng{0x0de};
    Family family{false, false, false, false};
    unsigned interesting = 0;

    for (int iter = 0; iter < 300; ++iter) {
        auto pattern = random_graph(4, 0.5, 0.0, family, rng);
        auto target = random_graph(6, 0.7, 0.0, family, rng);

        auto params = make_params(Injectivity::Injective, false);
        params.count_solutions = true;
        params.value_saving = rng() % 2;
        params.variable_ordering_heuristic = (rng() % 2) ? VariableOrdering::DomWdeg : VariableOrdering::Dom;
        params.branch_first_on = random_vertices(pattern, 2, rng);
        params.branch_assigning_first = random_vertices(target, 3, rng);

        auto rank = [&](int t) {
            auto & l = params.branch_assigning_first;
            return int(find(l.begin(), l.end(), to_string(t)) - l.begin());
        };

        vector<vector<int>> values;
        params.enumerate_callback = [&](const VertexToVertexMapping & mapping) {
            vector<int> v;
            for (auto & p : params.branch_first_on)
                v.push_back(mapping.at(stoi(p)));
            values.push_back(v);
            return true;
        };
        solve_homomorphism_problem(pattern, target, params);

        INFO("iteration " << iter << "\n  pattern:" << describe(pattern) << "\n  target:" << describe(target));
        set<vector<int>> finished_with;
        for (unsigned i = 1; i < values.size(); ++i) {
            if (values[i] == values[i - 1])
                continue;
            ++interesting;

            unsigned d = 0;
            while (values[i][d] == values[i - 1][d])
                ++d;
            CHECK(rank(values[i - 1][d]) <= rank(values[i][d]));

            finished_with.insert(values[i - 1]);
            CHECK(! finished_with.contains(values[i]));
        }
    }

    CHECK(interesting > 1000);
}

TEST_CASE("splitting into components refuses a limit of zero, and a statement or table limit on its own")
{
    InputGraph pattern{2, false, false}, target{3, false, false};
    auto params = make_params(Injectivity::NonInjective, false);
    params.count_solutions = true;
    params.split_components = 1;
    CHECK(solve_homomorphism_problem(pattern, target, params).solution_count == 9);
    params.split_components = 0;
    CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
    params.split_components = std::nullopt;
    params.split_statement = "unused.stmt";
    CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
    params.split_statement = std::nullopt;
    params.split_table_limit = 1000;
    CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
}

// Splitting into components must not change the count. The oracle above can only afford
// patterns too small to split much, so this compares against plain counting -- which the
// oracle does check -- on sparser and larger patterns, where the unassigned vertices fall
// apart into components often, and the components themselves split again once some of
// their vertices are assigned.
TEST_CASE("random instances: splitting into components matches plain counting")
{
    mt19937 rng{0x5b1e};

    unsigned long long splits = 0, nested_splits = 0, clears = 0;
    unsigned long long staged_concluded_early = 0, staged_concluded_with_solutions = 0, staged_went_on = 0,
                       staged_abandoned = 0;
    unsigned long long tried = 0, tried_and_made = 0, abandoned = 0, abandoned_for_pairs = 0, known_too_large = 0, abandoned_for_work = 0;
    for (auto & family : all_families()) {
        for (int iter = 0; iter < 100; ++iter) {
            int np = 4 + int(rng() % 5); // 4..8
            int nt = 4 + int(rng() % 4); // 4..7
            double pattern_density = 0.05 + (rng() % 30) / 100.0;
            double target_density = 0.2 + (rng() % 80) / 100.0;

            auto pattern = random_graph(np, pattern_density, 0.3, family, rng);
            auto target = random_graph(nt, target_density, 0.3, family, rng);

            for (auto injectivity : {Injectivity::Injective, Injectivity::NonInjective}) {
                auto params = make_params(injectivity, false);
                params.count_solutions = true;
                auto plain = solve_homomorphism_problem(pattern, target, params);
                REQUIRE(plain.complete);

                // The thresholds cover splitting only where the clash set is empty, a little,
                // and always. Without a limit, the caches are also run with room for one
                // entry, so that they are emptied all the time.
                for (auto [threshold, cache_limit] : {pair{1ull, 1ull << 30}, pair{64ull, 1ull << 30}, pair{4096ull, 1ull << 30},
                         pair{~0ull, 1ull << 30}, pair{~0ull, 1ull}}) {
                    INFO("family " << family.name() << ", iteration " << iter
                                   << ", |pattern|=" << np << ", |target|=" << nt
                                   << ", injectivity=" << int(injectivity) << ", threshold=" << threshold
                                   << ", cache limit=" << cache_limit
                                   << "\n  pattern:" << describe(pattern)
                                   << "\n  target:" << describe(target)
                                   << "\n  plain=" << plain.solution_count);

                    params.split_components = threshold;
                    params.split_cache_limit = cache_limit;
                    auto split = solve_homomorphism_problem(pattern, target, params);
                    CHECK(split.solution_count == plain.solution_count);
                    CHECK(split.complete);
                    splits += stat(split, "splits");
                    nested_splits += stat(split, "nested_splits");
                    clears += stat(split, "split_cache_clears");
                }

                // Staged, with first rounds of one and of four backtracks. The first round
                // does not split, and counts solutions against its budget: if it concludes,
                // its count is the answer, and otherwise it takes back what it counted and the
                // second round splits from the start. Both must be seen, and a first round
                // that concludes with solutions, or this has tested only some of them. Then
                // the same when the second round also abandons splits.
                for (auto [budget, threshold, tables] : {
                         std::tuple{1u, ~0ull, std::optional<unsigned long long>{}},
                         std::tuple{4u, ~0ull, std::optional<unsigned long long>{}},
                         std::tuple{1u, 1ull, std::optional{5ull}},
                         std::tuple{4u, 16ull, std::optional{1ull}}}) {
                    INFO("family " << family.name() << ", iteration " << iter
                                   << ", |pattern|=" << np << ", |target|=" << nt
                                   << ", injectivity=" << int(injectivity) << ", staged, first round " << budget
                                   << ", threshold=" << threshold << ", table limit=" << (tables ? std::to_string(*tables) : "none")
                                   << "\n  pattern:" << describe(pattern)
                                   << "\n  target:" << describe(target)
                                   << "\n  plain=" << plain.solution_count);
                    params.split_components = threshold;
                    params.split_table_limit = tables;
                    params.split_cache_limit = 1ull << 30;
                    params.staged = true;
                    params.staged_first_round_backtracks = budget;
                    auto staged = solve_homomorphism_problem(pattern, target, params);
                    CHECK(staged.solution_count == plain.solution_count);
                    CHECK(staged.complete);
                    auto rounds = stat(staged, "staged_rounds");
                    staged_concluded_early += (1 == rounds);
                    staged_concluded_with_solutions += (1 == rounds && staged.solution_count > 0);
                    staged_went_on += (2 == rounds);
                    staged_abandoned += stat(staged, "split_abandoned");
                    params.staged = false;
                    params.split_table_limit = std::nullopt;
                }

                // Likewise when splits over the threshold are tried, and abandoned for
                // ordinary search when their tables or the pairs to combine are too many. The
                // limits go from one that nearly everything reaches, at any depth, to ones that
                // only some do; and with and without stopping when too much has been wasted.
                params.split_cache_limit = 1ull << 30;
                for (auto [threshold, tables, pairs, waste, cache_limit] : {
                         std::tuple{1ull, 0ull, 1ull << 30, 100u, 1ull << 30},
                         std::tuple{1ull, 1ull, 1ull << 30, 100u, 1ull << 30},
                         std::tuple{1ull, 5ull, 1ull << 30, 100u, 1ull << 30},
                         std::tuple{16ull, 20ull, 1ull << 30, 100u, 1ull << 30},
                         std::tuple{16ull, 20ull, 1ull << 30, 0u, 1ull << 30},
                         std::tuple{1ull, 100ull, 1ull << 30, 100u, 1ull},
                         std::tuple{1ull, 1000ull, 4ull, 100u, 1ull << 30},
                         std::tuple{64ull, 1000ull, 50ull, 100u, 4096ull}}) {
                    INFO("family " << family.name() << ", iteration " << iter
                                   << ", injectivity=" << int(injectivity) << ", threshold=" << threshold
                                   << ", table limit=" << tables << ", pair limit=" << pairs << ", waste=" << waste
                                   << ", cache limit=" << cache_limit
                                   << "\n  pattern:" << describe(pattern)
                                   << "\n  target:" << describe(target)
                                   << "\n  plain=" << plain.solution_count);

                    params.split_components = threshold;
                    params.split_table_limit = tables;
                    params.split_pair_limit = pairs;
                    params.split_waste_percent = waste;
                    params.split_cache_limit = cache_limit;
                    auto split = solve_homomorphism_problem(pattern, target, params);
                    CHECK(split.solution_count == plain.solution_count);
                    CHECK(split.complete);
                    tried += stat(split, "split_tried");
                    tried_and_made += stat(split, "split_tried_and_made");
                    abandoned += stat(split, "split_abandoned");
                    abandoned_for_pairs += stat(split, "split_abandoned_for_pairs");
                    known_too_large += stat(split, "split_known_too_large");
                    abandoned_for_work += stat(split, "split_abandoned_for_work");
                }
            }
        }
    }

    // otherwise the above has tested nothing
    CHECK(splits > 1000);
    CHECK(nested_splits > 100);
    CHECK(clears > 100);
    CHECK(staged_concluded_early > 500);
    CHECK(staged_concluded_with_solutions > 0);
    CHECK(staged_went_on > 2000);
    CHECK(staged_abandoned > 500);
    INFO("tried " << tried << ", made " << tried_and_made << ", abandoned " << abandoned << ", for pairs " << abandoned_for_pairs << ", known " << known_too_large << ", for work " << abandoned_for_work);
    CHECK(tried_and_made > 1000);
    CHECK(abandoned > 1000);
    CHECK(abandoned_for_pairs > 100);
    CHECK(known_too_large > 100);
    CHECK(abandoned_for_work > 100);
}

// Splitting with assumptions, which fix vertices before the first split, and with branching
// lists, which also apply inside each component's search. Plain counting with assumptions is
// what the oracle checks above.
TEST_CASE("random instances: splitting into components with assumptions and branching lists")
{
    mt19937 rng{0xa5b1};

    unsigned long long splits = 0, nested_splits = 0, abandoned = 0;
    unsigned cut_down = 0, emptied = 0, staged_went_on = 0;
    for (auto & family : all_families()) {
        for (int iter = 0; iter < 60; ++iter) {
            int np = 4 + int(rng() % 5); // 4..8
            int nt = 4 + int(rng() % 4); // 4..7
            auto pattern = random_graph(np, 0.05 + (rng() % 30) / 100.0, 0.3, family, rng);
            auto target = random_graph(nt, 0.2 + (rng() % 80) / 100.0, 0.3, family, rng);

            for (auto injectivity : {Injectivity::Injective, Injectivity::NonInjective}) {
                auto params = make_params(injectivity, false);
                params.count_solutions = true;
                auto unassumed = solve_homomorphism_problem(pattern, target, params);

                string description;
                for (unsigned i = 0, i_end = rng() % 3; i < i_end; ++i) {
                    params.assumptions.emplace_back(pattern.vertex_name(int(rng() % np)), target.vertex_name(int(rng() % nt)));
                    description += " " + params.assumptions.back().first + "=" + params.assumptions.back().second;
                }
                auto plain = solve_homomorphism_problem(pattern, target, params);
                REQUIRE(plain.complete);
                cut_down += plain.solution_count != 0 && plain.solution_count < unassumed.solution_count;
                emptied += plain.solution_count == 0 && unassumed.solution_count != 0;

                params.branch_first_on = random_vertices(pattern, rng() % 4, rng);
                params.branch_assigning_first = random_vertices(target, rng() % 4, rng);
                params.staged_first_round_backtracks = 1;
                for (auto [threshold, tables, staged] : {
                         std::tuple{1ull, std::optional<unsigned long long>{}, false},
                         std::tuple{64ull, std::optional<unsigned long long>{}, false},
                         std::tuple{~0ull, std::optional<unsigned long long>{}, false},
                         std::tuple{~0ull, std::optional<unsigned long long>{}, true},
                         std::tuple{1ull, std::optional{5ull}, false},
                         std::tuple{16ull, std::optional{1ull}, true}}) {
                    INFO("family " << family.name() << ", iteration " << iter
                                   << ", injectivity=" << int(injectivity) << ", threshold=" << threshold
                                   << ", table limit=" << (tables ? to_string(*tables) : "none") << ", staged=" << staged
                                   << "\n  pattern:" << describe(pattern)
                                   << "\n  target:" << describe(target)
                                   << "\n  assumptions:" << description
                                   << "\n  plain=" << plain.solution_count);
                    params.split_components = threshold;
                    params.split_table_limit = tables;
                    params.staged = staged;
                    auto split = solve_homomorphism_problem(pattern, target, params);
                    CHECK(split.solution_count == plain.solution_count);
                    CHECK(split.complete);
                    splits += stat(split, "splits");
                    nested_splits += stat(split, "nested_splits");
                    abandoned += stat(split, "split_abandoned");
                    staged_went_on += (2 == stat(split, "staged_rounds"));
                }
            }
        }
    }

    // otherwise the above has tested nothing
    CHECK(splits > 1000);
    CHECK(nested_splits > 100);
    CHECK(abandoned > 500);
    CHECK(staged_went_on > 500);
    CHECK(cut_down > 200);
    CHECK(emptied > 100);
}

namespace
{
    // A sample must be of different solutions, and as many as were asked for, if there are
    // that many. So asking for at least that many must give every solution.
    auto check_sample(const HomomorphismResult & result, const set<map<int, int>> & solutions, unsigned long long how_many) -> void
    {
        CHECK(result.complete);
        CHECK(result.solution_count == loooong{(unsigned long)solutions.size()});
        set<map<int, int>> sample(result.sampled_solutions.begin(), result.sampled_solutions.end());
        CHECK(sample.size() == result.sampled_solutions.size());
        CHECK(sample.size() == std::min<unsigned long long>(how_many, solutions.size()));
        CHECK(std::includes(solutions.begin(), solutions.end(), sample.begin(), sample.end()));
    }
}

TEST_CASE("random instances: samples are of different solutions, and all of them if asked")
{
    mt19937 rng{0x5a3b};
    unsigned some = 0, splits = 0, abandoned = 0, staged_went_on = 0;

    for (auto & family : all_families())
        for (int iter = 0; iter < 8; ++iter) {
            int np = 1 + int(rng() % 5); // 1..5
            int nt = 1 + int(rng() % 6); // 1..6
            auto pattern = random_graph(np, (rng() % 60) / 100.0, 0.3, family, rng);
            auto target = random_graph(nt, (rng() % 100) / 100.0, 0.3, family, rng);

            for (auto injectivity : {Injectivity::Injective, Injectivity::LocallyInjective, Injectivity::NonInjective})
                for (bool induced : {false, true}) {
                    auto solutions = brute_force_solutions(pattern, target,
                        injectivity == Injectivity::Injective, injectivity == Injectivity::LocallyInjective, induced);
                    for (auto how_many : {0ull, 1ull, 3ull, ~0ull}) {
                        INFO("family " << family.name() << ", iteration " << iter
                                       << ", induced=" << induced << ", injectivity=" << int(injectivity) << ", sample of " << how_many
                                       << "\n  pattern:" << describe(pattern)
                                       << "\n  target:" << describe(target)
                                       << "\n  oracle=" << solutions.size());
                        some += how_many > 0 && how_many < solutions.size();

                        auto params = make_params(injectivity, induced);
                        params.count_solutions = true;
                        params.sample_solutions = how_many;
                        params.sample_seed = rng();
                        params.heuristic_seed = rng();
                        params.staged = rng() % 2;
                        params.staged_first_round_backtracks = 1;
                        if (rng() % 2)
                            params.restarts_schedule = make_unique<GeometricRestartsSchedule>(1.0, 1.0);
                        check_sample(solve_homomorphism_problem(pattern, target, params), solutions, how_many);

                        if (induced || injectivity == Injectivity::LocallyInjective)
                            continue;

                        // now from a counting statement, with nothing taken back, and with
                        // splits abandoned and the statement's nodes not always shared
                        params.restarts_schedule = make_unique<NoRestartsSchedule>();
                        for (auto [threshold, tables, cache_limit] : {
                                 std::tuple{~0ull, std::optional<unsigned long long>{}, 1ull << 30},
                                 std::tuple{1ull, std::optional{1ull}, 1ull << 30},
                                 std::tuple{1ull, std::optional{3ull}, 1000ull}}) {
                            INFO("threshold " << threshold << ", tables " << (tables ? to_string(*tables) : "none"));
                            params.split_components = threshold;
                            params.split_table_limit = tables;
                            params.split_cache_limit = cache_limit;
                            auto result = solve_homomorphism_problem(pattern, target, params);
                            check_sample(result, solutions, how_many);
                            splits += stat(result, "splits");
                            abandoned += stat(result, "split_abandoned");
                            staged_went_on += 2 == stat(result, "staged_rounds");
                        }
                    }
                }
        }

    // otherwise the above has tested nothing
    CHECK(some > 200);
    CHECK(splits > 300);
    CHECK(abandoned > 50);
    CHECK(staged_went_on > 200);
}

// With threads, a search can also finish by restarting when nothing is left, and must then say
// that it finished. Stopping early is different, and must not say so.
TEST_CASE("threaded counting says whether it finished")
{
    mt19937 rng{0x7c0};
    Family family{false, false, false, false};
    for (int iter = 0; iter < 60; ++iter) {
        auto pattern = random_graph(4, 0.5, 0.0, family, rng);
        auto target = random_graph(6, 0.5, 0.0, family, rng);
        auto solutions = brute_force_solutions(pattern, target, true, false, false);
        INFO("iteration " << iter << "\n  pattern:" << describe(pattern) << "\n  target:" << describe(target));

        for (bool delay : {false, true}) {
            auto params = make_params(Injectivity::Injective, false);
            params.count_solutions = true;
            params.n_threads = 3;
            params.delay_thread_creation = delay;
            params.restarts_schedule = make_unique<LubyRestartsSchedule>(1);
            auto finished = solve_homomorphism_problem(pattern, target, params);
            CHECK(finished.complete);
            CHECK(finished.solution_count == loooong{(unsigned long)solutions.size()});

            params.count_solutions = false;
            params.timeout = make_shared<Timeout>(0s);
            auto decided = solve_homomorphism_problem(pattern, target, params);
            CHECK(decided.complete);
            CHECK(decided.mapping.empty() == solutions.empty());

            // no thread can get past a solution that has not been counted yet
            params.count_solutions = true;
            params.enumerate_callback = [](const VertexToVertexMapping &) { return false; };
            params.timeout = make_shared<Timeout>(0s);
            if (solutions.size() > 3) {
                auto stopped = solve_homomorphism_problem(pattern, target, params);
                CHECK(! stopped.complete);
            }
        }
    }
}

TEST_CASE("samples with threads are of different solutions, and all of them if asked")
{
    mt19937 rng{0x7a3b};
    Family family{false, false, false, false};
    for (int iter = 0; iter < 30; ++iter) {
        auto pattern = random_graph(4, 0.5, 0.0, family, rng);
        auto target = random_graph(6, 0.7, 0.0, family, rng);
        auto solutions = brute_force_solutions(pattern, target, true, false, false);
        for (auto how_many : {3ull, ~0ull}) {
            auto params = make_params(Injectivity::Injective, false);
            params.count_solutions = true;
            params.n_threads = 3;
            params.restarts_schedule = make_unique<GeometricRestartsSchedule>(2.0, 1.5);
            params.sample_solutions = how_many;
            INFO("iteration " << iter << "\n  pattern:" << describe(pattern) << "\n  target:" << describe(target));
            check_sample(solve_homomorphism_problem(pattern, target, params), solutions, how_many);
        }
    }
}

// Whatever order the search finds solutions in, and however they are split up, every pair of
// solutions must be equally likely: here, for a path on two vertices and two on their own,
// into a path on five.
TEST_CASE("samples are uniform")
{
    InputGraph pattern{4, false, false}, target{5, false, false};
    pattern.add_edge(0, 1);
    for (int i = 0; i < 4; ++i)
        target.add_edge(i, i + 1);

    for (int mode : {0, 1, 2}) {
        INFO("mode " << mode);
        map<map<int, int>, unsigned> singles;
        unsigned in_order = 0, different_edge = 0;
        loooong count;
        const unsigned runs = 7'200;
        for (unsigned seed = 0; seed < runs; ++seed) {
            auto params = make_params(Injectivity::Injective, false);
            params.count_solutions = true;
            params.sample_solutions = 2;
            params.sample_seed = seed;
            if (0 != mode)
                params.split_components = (1 == mode) ? ~0ull : 1ull;
            if (2 == mode)
                params.split_table_limit = 2;
            auto result = solve_homomorphism_problem(pattern, target, params);
            count = result.solution_count;
            REQUIRE(result.sampled_solutions.size() == 2);
            auto & a = result.sampled_solutions[0];
            auto & b = result.sampled_solutions[1];
            ++singles[a];
            in_order += a < b;
            different_edge += std::minmax(a.at(0), a.at(1)) != std::minmax(b.at(0), b.at(1));
        }

        // Eight places for the edge, then three values in order for the other two. The first
        // of the pair alone is uniform, it is as likely to be the smaller, and the two have
        // different edges as often as different solutions do.
        REQUIRE(count == 48);
        CHECK(singles.size() == 48);
        double statistic = 0, expected = runs / 48.0;
        for (auto & [_, n] : singles)
            statistic += (n - expected) * (n - expected) / expected;
        CHECK(std::abs(statistic - 47) < 6 * std::sqrt(2 * 47.0));
        auto close = [&](unsigned n, double p) { return std::abs(n - runs * p) < 5 * std::sqrt(runs * p * (1 - p)); };
        CHECK(close(in_order, 0.5));
        CHECK(close(different_edge, 36.0 / 47.0));
    }
}

TEST_CASE("the heuristic seed decides the search, and the sample seed does not")
{
    mt19937 rng{0x5eed};
    Family family{false, false, false, false};
    auto pattern = random_graph(5, 0.5, 0.0, family, rng);
    auto target = random_graph(11, 0.5, 0.0, family, rng);

    auto solve = [&](std::optional<unsigned> heuristic_seed, unsigned long long sample_seed) {
        auto params = make_params(Injectivity::Injective, false);
        params.count_solutions = true;
        params.sample_solutions = 5;
        params.sample_seed = sample_seed;
        if (heuristic_seed)
            params.heuristic_seed = *heuristic_seed;
        // the order that solutions come in is as good as the search tree
        vector<map<int, int>> order;
        params.enumerate_callback = [&](const VertexToVertexMapping & mapping) {
            order.push_back(mapping);
            return true;
        };
        auto result = solve_homomorphism_problem(pattern, target, params);
        return pair{order, result.sampled_solutions};
    };

    auto fixed = solve(std::nullopt, 1);
    REQUIRE(fixed.first.size() > 100);
    CHECK(solve(std::nullopt, 1) == fixed);
    CHECK(solve(mt19937::default_seed, 1) == fixed);
    auto other_sample = solve(std::nullopt, 2);
    CHECK(other_sample.first == fixed.first);
    CHECK(other_sample.second != fixed.second);
    auto other_search = solve(1, 1);
    CHECK(other_search.first != fixed.first);
    CHECK(solve(1, 1) == other_search);
}

TEST_CASE("a sample needs counting, and the whole search")
{
    InputGraph pattern{2, false, false}, target{4, false, false};
    auto params = make_params(Injectivity::Injective, false);
    params.sample_solutions = 2;
    CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
    params.count_solutions = true;
    CHECK(solve_homomorphism_problem(pattern, target, params).sampled_solutions.size() == 2);
    CHECK_THROWS_AS(solve_sip_by_decomposition(pattern, target, params), UnsupportedConfiguration);

    unsigned seen = 0;
    params.enumerate_callback = [&](const VertexToVertexMapping &) { return ++seen < 5; };
    auto stopped = solve_homomorphism_problem(pattern, target, params);
    CHECK(! stopped.complete);
    CHECK(stopped.solution_count == 5);
    CHECK(stopped.sampled_solutions.empty());
}

namespace
{
    // A random graph of the given family that has this automorphism, and maybe others: what is
    // at each pair of vertices is decided once for the whole of the pair's orbit.
    auto random_symmetric_graph(const vector<int> & automorphism, double edge_probability, double loop_probability,
        const Family & family, mt19937 & rng) -> InputGraph
    {
        int n = int(automorphism.size());
        InputGraph g{n, family.vertex_labels, family.edge_labels, family.directed};
        uniform_real_distribution<double> dist{0.0, 1.0};
        set<pair<int, int>> seen;
        vector<bool> labelled(n, false);

        for (int v = 0; v < n; ++v) {
            if (family.vertex_labels && ! labelled[v]) {
                auto label = random_label(rng);
                for (int i = v; ! labelled[i]; i = automorphism[i]) {
                    labelled[i] = true;
                    g.set_vertex_label(i, label);
                }
            }

            for (int w = 0; w < n; ++w) {
                if (seen.contains({v, w}))
                    continue;
                bool add = dist(rng) < (v == w ? (family.loops ? loop_probability : 0.0) : edge_probability);
                auto label = family.edge_labels ? random_label(rng) : "";
                for (int a = v, b = w; ! seen.contains({a, b}); a = automorphism[a], b = automorphism[b]) {
                    seen.emplace(a, b);
                    if (! family.directed)
                        seen.emplace(b, a);
                    if (add && family.directed)
                        g.add_directed_edge(a, b, label);
                    else if (add && family.edge_labels)
                        g.add_edge(a, b, label);
                    else if (add)
                        g.add_edge(a, b);
                }
            }
        }
        return g;
    }

    auto random_permutation(int n, mt19937 & rng) -> vector<int>
    {
        vector<int> result(n);
        for (int i = 0; i < n; ++i)
            result[i] = i;
        std::shuffle(result.begin(), result.end(), rng);
        return result;
    }

    struct SymmetryOptions
    {
        Symmetries how;
        bool of_pattern, of_target, exact;
    };

    constexpr SymmetryOptions all_symmetry_options[] = {
        {Symmetries::Delete, true, false, true},
        {Symmetries::Delete, true, false, false},
        {Symmetries::Delete, false, true, true},
        {Symmetries::Delete, false, true, false},
        {Symmetries::Delete, true, true, true},
        {Symmetries::Delete, true, true, false},
        {Symmetries::Skip, true, false, true},
        {Symmetries::Skip, true, false, false},
        {Symmetries::Skip, false, true, true},
        {Symmetries::Skip, false, true, false},
        {Symmetries::Skip, true, true, true},
        {Symmetries::Skip, true, true, false}};

    auto use_symmetries(HomomorphismParams & params, const SymmetryOptions & symmetry) -> void
    {
        params.pattern_symmetries = symmetry.of_pattern ? symmetry.how : Symmetries::Ignore;
        params.target_symmetries = symmetry.of_target ? symmetry.how : Symmetries::Ignore;
        params.exact_pattern_stabilisers = params.exact_target_stabilisers = symmetry.exact;
    }

    auto describe(const SymmetryOptions & symmetry) -> string
    {
        return string{symmetry.how == Symmetries::Delete ? "delete" : "skip"} + (symmetry.of_pattern ? " pattern" : "") +
            (symmetry.of_target ? " target" : "") + (symmetry.exact ? " exact" : " generators");
    }
}

// Everything that symmetry deletes is implied, so it should be right for every kind of
// injectivity, and with every other option that affects the search.
TEST_CASE("random instances: deciding with symmetries matches the brute-force oracle")
{
    mt19937 rng{0x5eed};
    unsigned long long deletions = 0, skips = 0, unsatisfiable_with_symmetry = 0, satisfiable_with_symmetry = 0;

    for (auto & family : all_families()) {
        for (int iter = 0; iter < 40; ++iter) {
            int np = 2 + int(rng() % 3); // 2..4
            int nt = 2 + int(rng() % 4); // 2..5
            auto pattern = random_symmetric_graph(random_permutation(np, rng), (rng() % 100) / 100.0, 0.3, family, rng);
            auto target = random_symmetric_graph(random_permutation(nt, rng), (rng() % 100) / 100.0, 0.5, family, rng);

            for (auto injectivity : {Injectivity::Injective, Injectivity::LocallyInjective, Injectivity::NonInjective}) {
                for (bool induced : {false, true}) {
                    auto expected = brute_force_solutions(pattern, target, injectivity == Injectivity::Injective,
                        injectivity == Injectivity::LocallyInjective, induced);

                    for (auto & symmetry : all_symmetry_options)
                        for (int search = 0; search < 4; ++search) {
                            auto params = make_params(injectivity, induced);
                            auto options = randomise_search(params, rng);
                            // a clique pattern should be searched for too, not handed to the clique solver
                            params.clique_detection = false;
                            use_symmetries(params, symmetry);
                            INFO("family " << family.name() << ", iteration " << iter
                                           << ", induced=" << induced << ", injectivity=" << int(injectivity)
                                           << ", symmetries=" << describe(symmetry)
                                           << ", options:" << options
                                           << "\n  pattern:" << describe(pattern)
                                           << "\n  target:" << describe(target)
                                           << "\n  oracle=" << expected.size());
                            auto result = solve_homomorphism_problem(pattern, target, params);
                            CHECK(result.complete);
                            CHECK((! result.mapping.empty()) == (! expected.empty()));
                            CHECK((result.mapping.empty() || expected.contains(result.mapping)));

                            auto used = stat(result, "symmetry_deletions") + stat(result, "symmetry_wipeouts") + stat(result, "symmetry_skipped_branches");
                            (symmetry.how == Symmetries::Delete ? deletions : skips) += used;
                            if (used)
                                ++(expected.empty() ? unsatisfiable_with_symmetry : satisfiable_with_symmetry);
                        }
                }
            }
        }
    }

    // or else this has tested nothing
    INFO("deletions=" << deletions << ", skips=" << skips << ", unsatisfiable=" << unsatisfiable_with_symmetry << ", satisfiable=" << satisfiable_with_symmetry);
    CHECK(deletions > 5000);
    CHECK(skips > 200);
    CHECK(unsatisfiable_with_symmetry > 1000);
    CHECK(satisfiable_with_symmetry > 200);
}

// Larger instances, where symmetry does more, compared with the solver without it. When what a
// search node does depends only on that node, skipping leaves a subtree of the search tree
// without symmetry, so it cannot be larger.
TEST_CASE("random instances: symmetries on larger instances, and skipping is never worse")
{
    mt19937 rng{0x5eed};
    unsigned long long nodes_without = 0, nodes_skipping = 0, nodes_deleting = 0, fewer = 0, unsatisfiable = 0;

    for (auto & family : all_families()) {
        // Without much filtering, or there is little left to search. Labels and directions need
        // a denser target and a sparser pattern for it not to be refuted straight away.
        int constrained = int(family.vertex_labels) + int(family.edge_labels) + int(family.directed);
        for (int iter = 0; iter < 200; ++iter) {
            double pattern_density = (0.3 + (rng() % 50) / 100.0) / (1 + constrained);
            double target_density = 0.3 + 0.1 * constrained + (rng() % 30) / 100.0;
            auto pattern = random_symmetric_graph(random_permutation(6 + int(rng() % 4), rng), pattern_density, 0.1, family, rng);
            int target_size = 12 + int(rng() % 6);
            auto target = (rng() % 2) ? random_graph(target_size, target_density, 0.4, family, rng)
                                      : random_symmetric_graph(random_permutation(target_size, rng), target_density, 0.4, family, rng);
            bool induced = rng() % 2, no_supplementals = 0 != rng() % 4;
            auto injectivity = std::array{Injectivity::Injective, Injectivity::Injective, Injectivity::LocallyInjective, Injectivity::NonInjective}[rng() % 4];

            auto solve = [&](const SymmetryOptions * symmetry, unsigned threads) {
                auto params = make_params(injectivity, induced);
                params.clique_detection = false;
                params.no_supplementals = no_supplementals;
                params.no_nds = no_supplementals;
                params.value_ordering_heuristic = ValueOrdering::None;
                if (symmetry)
                    use_symmetries(params, *symmetry);
                if (1 != threads) {
                    params.n_threads = threads;
                    params.restarts_schedule = make_unique<GeometricRestartsSchedule>(2.0, 1.5);
                }
                auto result = solve_homomorphism_problem(pattern, target, params);
                CHECK(result.complete);
                if (! result.mapping.empty())
                    CHECK_NOTHROW(verify_homomorphism(pattern, target, injectivity == Injectivity::Injective,
                        injectivity == Injectivity::LocallyInjective, induced, result.mapping));
                return result;
            };

            INFO("family " << family.name() << ", iteration " << iter << ", induced=" << induced
                           << ", injectivity=" << int(injectivity) << ", no_supplementals=" << no_supplementals
                           << "\n  pattern:" << describe(pattern)
                           << "\n  target:" << describe(target));
            auto without = solve(nullptr, 1);
            unsatisfiable += without.mapping.empty();
            nodes_without += without.nodes;
            for (auto & symmetry : all_symmetry_options) {
                INFO("symmetries=" << describe(symmetry));
                auto with = solve(&symmetry, 1);
                CHECK(with.mapping.empty() == without.mapping.empty());
                if (Symmetries::Skip == symmetry.how) {
                    CHECK(with.nodes <= without.nodes);
                    CHECK(with.propagations <= without.propagations);
                    // the first solution found is not one that is skipped
                    CHECK(with.mapping == without.mapping);
                }
                if (symmetry.exact && symmetry.of_pattern && symmetry.of_target) {
                    (Symmetries::Skip == symmetry.how ? nodes_skipping : nodes_deleting) += with.nodes;
                    fewer += with.nodes < without.nodes;
                }
                if (0 == iter % 20)
                    CHECK(solve(&symmetry, 3).mapping.empty() == without.mapping.empty());
            }
        }
    }

    INFO("nodes: without=" << nodes_without << ", skipping=" << nodes_skipping << ", deleting=" << nodes_deleting
                           << ", fewer=" << fewer << ", unsatisfiable=" << unsatisfiable << " ");
    CHECK(fewer > 300);
    CHECK(unsatisfiable > 200);
    CHECK(nodes_skipping < nodes_without);
    CHECK(nodes_deleting < nodes_without);
}

namespace
{
    // Counting needs a single search, and only deletes.
    auto count_with_symmetries(const InputGraph & pattern, const InputGraph & target, HomomorphismParams & params,
        const SymmetryOptions & symmetry) -> HomomorphismResult
    {
        use_symmetries(params, symmetry);
        params.count_solutions = true;
        params.staged = false;
        params.restarts_schedule = make_unique<NoRestartsSchedule>();
        return solve_homomorphism_problem(pattern, target, params);
    }
}

// Each solution found counts for its images, which when two vertices can take values in the same
// orbit, is not by a whole number for each.
TEST_CASE("random instances: counting with symmetries matches the brute-force oracle")
{
    mt19937 rng{0x5eed};
    // by injectivity, and then whose symmetries
    unsigned long long fewer_found[3][3] = {}, divided[3][3] = {};

    for (auto & family : all_families()) {
        for (int iter = 0; iter < 50; ++iter) {
            int np = 2 + int(rng() % 3); // 2..4
            int nt = 2 + int(rng() % 5); // 2..6
            if (4 == np && 6 == nt)
                nt = 5;
            auto pattern = random_symmetric_graph(random_permutation(np, rng), (rng() % 100) / 100.0, 0.3, family, rng);
            auto target = random_symmetric_graph(random_permutation(nt, rng), (rng() % 100) / 100.0, 0.5, family, rng);

            for (auto injectivity : {Injectivity::Injective, Injectivity::LocallyInjective, Injectivity::NonInjective}) {
                for (bool induced : {false, true}) {
                    auto expected = brute_force_solutions(pattern, target, injectivity == Injectivity::Injective,
                        injectivity == Injectivity::LocallyInjective, induced);

                    for (auto & symmetry : all_symmetry_options) {
                        if (Symmetries::Delete != symmetry.how)
                            continue;
                        for (int search = 0; search < 4; ++search) {
                            auto params = make_params(injectivity, induced);
                            auto options = randomise_search(params, rng);
                            params.value_ordering_heuristic = std::array{ValueOrdering::None, ValueOrdering::Degree, ValueOrdering::Biased, ValueOrdering::Random}[rng() % 4];
                            INFO("family " << family.name() << ", iteration " << iter
                                           << ", induced=" << induced << ", injectivity=" << int(injectivity)
                                           << ", symmetries=" << describe(symmetry)
                                           << ", options:" << options
                                           << "\n  pattern:" << describe(pattern)
                                           << "\n  target:" << describe(target));
                            auto result = count_with_symmetries(pattern, target, params, symmetry);
                            CHECK(result.complete);
                            CHECK(result.solution_count == loooong{static_cast<unsigned long>(expected.size())});

                            auto whose = symmetry.of_pattern && symmetry.of_target ? 2 : symmetry.of_target ? 1
                                                                                                            : 0;
                            bool has_symmetries = stat(result, "pattern_automorphism_generators") + stat(result, "target_automorphism_generators") > 0;
                            fewer_found[int(injectivity)][whose] += has_symmetries && stat(result, "symmetry_solutions_found") < expected.size();
                            divided[int(injectivity)][whose] += stat(result, "symmetry_solutions_divided") > 0;
                        }
                    }
                }
            }
        }
    }

    for (auto injectivity : {Injectivity::Injective, Injectivity::LocallyInjective, Injectivity::NonInjective})
        for (int whose = 0; whose < 3; ++whose) {
            INFO("injectivity=" << int(injectivity) << ", whose=" << whose);
            CHECK(fewer_found[int(injectivity)][whose] > 300);
            // never for the target's alone, nor for the pattern's alone if it is injective
            if (1 == whose || (0 == whose && Injectivity::Injective == injectivity))
                CHECK(divided[int(injectivity)][whose] == 0);
            else
                CHECK(divided[int(injectivity)][whose] > 100);
        }
}

TEST_CASE("random instances: counting with symmetries matches plain counting on larger instances")
{
    mt19937 rng{0x5eed};
    unsigned long long nodes_without = 0, nodes_with = 0, with_solutions = 0;

    for (auto & family : all_families()) {
        int constrained = int(family.vertex_labels) + int(family.edge_labels) + int(family.directed);
        for (int iter = 0; iter < 60; ++iter) {
            auto injectivity = std::array{Injectivity::Injective, Injectivity::Injective, Injectivity::LocallyInjective, Injectivity::NonInjective}[rng() % 4];
            double pattern_density = (0.4 + (rng() % 40) / 100.0) / (1 + 0.5 * constrained);
            double target_density = 0.3 + 0.05 * constrained + (rng() % 30) / 100.0;
            auto pattern = random_symmetric_graph(random_permutation(4 + int(rng() % 3), rng), pattern_density, 0.1, family, rng);
            auto target = random_symmetric_graph(random_permutation(7 + int(rng() % 3), rng), target_density, 0.4, family, rng);
            bool induced = rng() % 2;
            INFO("family " << family.name() << ", iteration " << iter << ", induced=" << induced << ", injectivity=" << int(injectivity)
                           << "\n  pattern:" << describe(pattern)
                           << "\n  target:" << describe(target));

            auto plain = make_params(injectivity, induced);
            plain.count_solutions = true;
            auto without = solve_homomorphism_problem(pattern, target, plain);
            with_solutions += without.solution_count != loooong{0};
            for (auto & symmetry : all_symmetry_options) {
                if (Symmetries::Delete != symmetry.how)
                    continue;
                INFO("symmetries=" << describe(symmetry));
                auto params = make_params(injectivity, induced);
                auto with = count_with_symmetries(pattern, target, params, symmetry);
                CHECK(with.complete);
                CHECK(with.solution_count == without.solution_count);
                if (symmetry.exact && symmetry.of_pattern && symmetry.of_target) {
                    nodes_without += without.nodes;
                    nodes_with += with.nodes;
                }
            }
        }
    }

    INFO("nodes: without=" << nodes_without << ", with=" << nodes_with << ", with solutions: " << with_solutions);
    CHECK(with_solutions > 200);
    CHECK(nodes_with * 2 < nodes_without);
}

// The pattern's symmetries become less than constraints, so this goes with everything except
// mappings that are not injective.
TEST_CASE("random instances: counting by ordering the pattern's symmetries matches the brute-force oracle")
{
    mt19937 rng{0x5eed};
    unsigned long long ordered = 0, several_orbits = 0, with_solutions = 0;

    for (auto & family : all_families()) {
        for (int iter = 0; iter < 60; ++iter) {
            int np = 2 + int(rng() % 4); // 2..5
            int nt = 3 + int(rng() % 3); // 3..5
            auto pattern = random_symmetric_graph(random_permutation(np, rng), (rng() % 100) / 100.0, 0.3, family, rng);
            auto target = random_symmetric_graph(random_permutation(nt, rng), (50 + rng() % 50) / 100.0, 0.5, family, rng);

            for (bool induced : {false, true}) {
                auto expected = brute_force_solutions(pattern, target, true, false, induced);
                for (int search = 0; search < 8; ++search) {
                    auto params = make_params(Injectivity::Injective, induced);
                    auto options = randomise_search(params, rng);
                    params.count_solutions = true;
                    params.pattern_symmetries = Symmetries::Order;
                    if (! induced && search % 2) {
                        params.restarts_schedule = make_unique<NoRestartsSchedule>();
                        params.split_components = std::array{1ull, 4ull, 1000000ull}[rng() % 3];
                        options += " split";
                        if (rng() % 2) {
                            params.split_table_limit = rng() % 10;
                            params.split_pair_limit = 10;
                            params.split_waste_percent = 100;
                            options += " limits";
                        }
                    }
                    else if (0 == search) {
                        params.staged = false;
                        params.n_threads = 3;
                        params.restarts_schedule = make_unique<GeometricRestartsSchedule>(1.0, 1.0);
                        options += " threads";
                    }
                    INFO("family " << family.name() << ", iteration " << iter << ", induced=" << induced
                                   << ", options:" << options
                                   << "\n  pattern:" << describe(pattern)
                                   << "\n  target:" << describe(target)
                                   << "\n  oracle=" << expected.size());
                    auto result = solve_homomorphism_problem(pattern, target, params);
                    CHECK(result.complete);
                    CHECK(result.solution_count == loooong{static_cast<unsigned long>(expected.size())});
                    ordered += stat(result, "pattern_orbits_ordered") > 0;
                    several_orbits += stat(result, "pattern_orbits_ordered") > 1;
                    with_solutions += stat(result, "pattern_orbits_ordered") > 0 && ! expected.empty();
                }
            }
        }
    }

    INFO("ordered=" << ordered << ", several orbits=" << several_orbits << ", with solutions=" << with_solutions);
    CHECK(ordered > 1000);
    CHECK(several_orbits > 200);
    CHECK(with_solutions > 500);
}

TEST_CASE("symmetries refuse what they cannot be used with")
{
    InputGraph pattern{3, false, false}, target{4, false, false};
    pattern.add_edge(0, 1);
    pattern.add_edge(1, 2);
    target.add_edge(0, 1);
    target.add_edge(1, 2);

    bool of_target = GENERATE(false, true);
    auto with_symmetries = [&] {
        auto params = make_params(Injectivity::Injective, false);
        (of_target ? params.target_symmetries : params.pattern_symmetries) = Symmetries::Delete;
        return params;
    };

    auto different = with_symmetries();
    (of_target ? different.pattern_symmetries : different.target_symmetries) = Symmetries::Skip;
    CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, different), UnsupportedConfiguration);

    auto plain = with_symmetries();
    CHECK(! solve_homomorphism_problem(pattern, target, plain).mapping.empty());

    auto counting = with_symmetries();
    counting.count_solutions = true;
    CHECK(solve_homomorphism_problem(pattern, target, counting).solution_count == loooong{2});

    // what counting with symmetries cannot do
    for (int what = 0; what < 9; ++what) {
        INFO("what=" << what);
        auto params = with_symmetries();
        params.count_solutions = true;
        switch (what) {
        case 0: (of_target ? params.target_symmetries : params.pattern_symmetries) = Symmetries::Skip; break;
        case 1: params.proof_options = ProofOptions{}; break;
        case 2: params.n_threads = 2; break;
        case 3: params.staged = true; break;
        case 4: params.restarts_schedule = make_unique<GeometricRestartsSchedule>(1.0, 1.0); break;
        case 5: params.split_components = 1000; break;
        case 6: params.enumerate_callback = [](const VertexToVertexMapping &) { return true; }; break;
        case 7: params.sample_solutions = 1; break;
        case 8: params.assumptions.emplace_back("0", "0"); break;
        }
        CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
    }

    auto assuming = with_symmetries();
    assuming.assumptions.emplace_back("0", "0");
    CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, assuming), UnsupportedConfiguration);

    auto less = with_symmetries();
    less.pattern_less_constraints.emplace_back("0", "2");
    CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, less), UnsupportedConfiguration);

    auto occurs_less = with_symmetries();
    occurs_less.target_occur_less_constraints.emplace_back("0", "2");
    CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, occurs_less), UnsupportedConfiguration);
}

TEST_CASE("ordering by symmetries refuses what it cannot be used with")
{
    InputGraph pattern{3, false, false}, target{4, false, false};
    pattern.add_edge(0, 1);
    pattern.add_edge(1, 2);
    target.add_edge(0, 1);
    target.add_edge(1, 2);

    auto ordering = [&] {
        auto params = make_params(Injectivity::Injective, false);
        params.count_solutions = true;
        params.pattern_symmetries = Symmetries::Order;
        return params;
    };

    auto plain = ordering();
    CHECK(solve_homomorphism_problem(pattern, target, plain).solution_count == loooong{2});

    for (int what = 0; what < 11; ++what) {
        INFO("what=" << what);
        auto params = ordering();
        switch (what) {
        case 0: params.count_solutions = false; break;
        case 1: params.injectivity = Injectivity::NonInjective; break;
        case 2: params.injectivity = Injectivity::LocallyInjective; break;
        case 3: params.target_symmetries = Symmetries::Delete; break;
        case 4:
            params.pattern_symmetries = Symmetries::Ignore;
            params.target_symmetries = Symmetries::Order;
            break;
        case 5: params.proof_options = ProofOptions{}; break;
        case 6: params.enumerate_callback = [](const VertexToVertexMapping &) { return true; }; break;
        case 7: params.sample_solutions = 1; break;
        case 8: params.assumptions.emplace_back("0", "0"); break;
        case 9: params.pattern_less_constraints.emplace_back("0", "2"); break;
        case 10: params.target_occur_less_constraints.emplace_back("0", "2"); break;
        }
        CHECK_THROWS_AS(solve_homomorphism_problem(pattern, target, params), UnsupportedConfiguration);
    }
}
