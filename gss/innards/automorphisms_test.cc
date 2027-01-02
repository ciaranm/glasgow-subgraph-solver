#include <gss/innards/automorphisms.hh>

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace gss;
using namespace gss::innards;

using std::mt19937;
using std::set;
using std::string;
using std::to_string;
using std::uniform_int_distribution;
using std::vector;

namespace
{
    auto brute_force_automorphisms(const InputGraph & graph) -> vector<Permutation>
    {
        vector<Permutation> result;
        Permutation p(graph.size());
        std::iota(p.begin(), p.end(), 0u);
        do {
            // deliberately not is_automorphism, which is being tested
            bool ok = true;
            for (int v = 0; ok && v < graph.size(); ++v) {
                ok = graph.vertex_label(v) == graph.vertex_label(int(p[v]));
                for (int w = 0; ok && w < graph.size(); ++w) {
                    ok = graph.adjacent(v, w) == graph.adjacent(int(p[v]), int(p[w]));
                    if (ok && graph.adjacent(v, w))
                        ok = graph.edge_label(v, w) == graph.edge_label(int(p[v]), int(p[w]));
                }
            }
            if (ok)
                result.push_back(p);
        } while (std::next_permutation(p.begin(), p.end()));
        return result;
    }

    // Check every orbit, under the stabiliser of some random sets of vertices.
    auto check_against_brute_force(const InputGraph & graph, mt19937 & rand) -> void
    {
        auto size = unsigned(graph.size());
        auto everything = brute_force_automorphisms(graph);
        auto generators = automorphism_generators(graph);
        for (auto & g : generators)
            REQUIRE(std::binary_search(everything.begin(), everything.end(), g));
        REQUIRE(PermutationGroup{size, generators}.order() == loooong{static_cast<unsigned long>(everything.size())});

        StabiliserOrbits exact{size, generators, Stabilisers::Exact}, fixing{size, generators, Stabilisers::FixingGenerators},
            forgetful{size, generators, Stabilisers::Exact, 1};
        vector<unsigned> vertices(size);
        std::iota(vertices.begin(), vertices.end(), 0u);
        for (unsigned round = 0; round < 4; ++round) {
            std::shuffle(vertices.begin(), vertices.end(), rand);
            for (unsigned n_fixed = 0; n_fixed < size; ++n_fixed) {
                vector<unsigned> fixed(vertices.begin(), vertices.begin() + n_fixed);
                vector<Permutation> stabiliser;
                for (auto & p : everything)
                    if (std::all_of(fixed.begin(), fixed.end(), [&](unsigned f) { return p[f] == f; }))
                        stabiliser.push_back(p);

                for (unsigned v = 0; v < size; ++v) {
                    set<unsigned> expected;
                    for (auto & p : stabiliser)
                        if (p[v] != v)
                            expected.insert(p[v]);

                    for (auto * orbits : {&exact, &fixing, &forgetful}) {
                        set<unsigned> found;
                        for (auto & [w, p] : orbits->orbit_with_representatives(fixed, v)) {
                            REQUIRE(p[v] == w);
                            REQUIRE(std::binary_search(stabiliser.begin(), stabiliser.end(), p));
                            REQUIRE(found.insert(w).second);
                        }
                        auto without = *orbits->orbit(fixed, v);
                        REQUIRE(without.size() == found.size());
                        REQUIRE(set<unsigned>(without.begin(), without.end()) == found);
                        if (orbits == &fixing)
                            REQUIRE(std::includes(expected.begin(), expected.end(), found.begin(), found.end()));
                        else
                            REQUIRE(found == expected);
                    }
                }
            }
        }

        // the chain's orbits are those under everything that fixes what came before
        loooong product{1};
        vector<unsigned> chain;
        for (auto & orbit : orbits_in_stabiliser_chain(graph)) {
            set<unsigned> expected, found;
            for (auto & p : everything)
                if (p[orbit.vertex] != orbit.vertex && std::all_of(chain.begin(), chain.end(), [&](unsigned f) { return p[f] == f; }))
                    expected.insert(p[orbit.vertex]);
            for (auto & [w, p] : orbit.others) {
                REQUIRE(p[orbit.vertex] == w);
                REQUIRE(std::binary_search(everything.begin(), everything.end(), p));
                REQUIRE(std::all_of(chain.begin(), chain.end(), [&](unsigned f) { return p[f] == f; }));
                REQUIRE(found.insert(w).second);
            }
            REQUIRE(! found.empty());
            REQUIRE(found == expected);
            product *= loooong{static_cast<unsigned long>(found.size() + 1)};
            chain.push_back(orbit.vertex);
        }
        REQUIRE(product == loooong{static_cast<unsigned long>(everything.size())});
    }
}

TEST_CASE("automorphisms of random graphs, against brute force")
{
    mt19937 rand;
    unsigned with_symmetries = 0;
    for (unsigned features = 0; features < 16; ++features) {
        bool loops = features & 1, directed = features & 2, vertex_labels = features & 4, edge_labels = features & 8;
        for (unsigned round = 0; round < 40; ++round) {
            int size = uniform_int_distribution(1, 6)(rand);
            int density = uniform_int_distribution(0, 10)(rand);
            auto label = [&] { return string(1, "ab"[uniform_int_distribution(0, 3)(rand) / 3]); };

            InputGraph graph{size, vertex_labels, edge_labels, directed};
            for (int v = 0; v < size; ++v) {
                if (vertex_labels)
                    graph.set_vertex_label(v, label());
                for (int w = directed ? 0 : v; w < size; ++w) {
                    if ((v == w && ! loops) || uniform_int_distribution(1, 10)(rand) > density)
                        continue;
                    if (directed)
                        graph.add_directed_edge(v, w, edge_labels ? label() : "");
                    else if (edge_labels)
                        graph.add_edge(v, w, label());
                    else
                        graph.add_edge(v, w);
                }
            }
            INFO("features " << features << " round " << round);
            check_against_brute_force(graph, rand);
            with_symmetries += ! automorphism_generators(graph).empty();
        }
    }
    CHECK(with_symmetries > 200);
}

TEST_CASE("automorphisms of symmetric graphs, against brute force")
{
    mt19937 rand;

    SECTION("no edges")
    {
        check_against_brute_force(InputGraph{6, false, false}, rand);
    }

    SECTION("cube")
    {
        InputGraph graph{8, false, false};
        for (int v = 0; v < 8; ++v)
            for (int bit : {1, 2, 4})
                if (! (v & bit))
                    graph.add_edge(v, v | bit);
        check_against_brute_force(graph, rand);
    }

    SECTION("K3,4")
    {
        InputGraph graph{7, false, false};
        for (int v = 0; v < 3; ++v)
            for (int w = 3; w < 7; ++w)
                graph.add_edge(v, w);
        check_against_brute_force(graph, rand);
    }

    SECTION("directed cycle, which cannot be reflected")
    {
        InputGraph graph{7, false, false, true};
        for (int v = 0; v < 7; ++v)
            graph.add_directed_edge(v, (v + 1) % 7, "");
        REQUIRE(PermutationGroup{7, automorphism_generators(graph)}.order() == loooong{7});
        check_against_brute_force(graph, rand);
    }

    SECTION("a cycle where edges both ways, and labels that differ by direction, matter")
    {
        InputGraph graph{6, false, true, true};
        for (int v = 0; v < 6; ++v) {
            graph.add_directed_edge(v, (v + 1) % 6, "a");
            graph.add_directed_edge((v + 1) % 6, v, v % 2 ? "b" : "a");
        }
        check_against_brute_force(graph, rand);
    }
}

TEST_CASE("automorphisms of larger graphs with known groups")
{
    SECTION("Petersen graph")
    {
        InputGraph graph{10, false, false};
        for (int v = 0; v < 5; ++v) {
            graph.add_edge(v, (v + 1) % 5);
            graph.add_edge(v, v + 5);
            graph.add_edge(v + 5, (v + 2) % 5 + 5);
        }
        PermutationGroup group{10, automorphism_generators(graph)};
        CHECK(group.order() == loooong{120});
        CHECK(group.stabiliser(3).order() == loooong{12});
        CHECK(group.stabiliser(3).stabiliser(3).order() == loooong{12});
    }

    SECTION("star, and its stabilisers")
    {
        const unsigned leaves = 60;
        InputGraph graph{int(leaves) + 1, false, false};
        for (unsigned v = 1; v <= leaves; ++v)
            graph.add_edge(0, int(v));
        PermutationGroup group{leaves + 1, automorphism_generators(graph)};
        for (unsigned fixed = 0; fixed < leaves; ++fixed) {
            loooong expected{1};
            for (unsigned i = 2; i <= leaves - fixed; ++i)
                expected *= loooong{static_cast<unsigned long>(i)};
            REQUIRE(group.order() == expected);
            group = group.stabiliser((fixed * 7) % leaves + 1);
        }
        CHECK(group.trivial());
    }

    SECTION("hypercube")
    {
        InputGraph graph{256, false, false};
        for (int v = 0; v < 256; ++v)
            for (int bit = 1; bit < 256; bit *= 2)
                if (! (v & bit))
                    graph.add_edge(v, v | bit);
        // 2^8 * 8!
        PermutationGroup group{256, automorphism_generators(graph)};
        CHECK(group.order() == loooong{256 * 40320});
        CHECK(group.stabiliser(100).order() == loooong{40320});
    }
}

TEST_CASE("completing a group, against brute force and known orders")
{
    // With no random elements, all that is there to begin with is what the generators gave.
    mt19937 rand;
    unsigned was_incomplete = 0;
    for (unsigned round = 0; round < 400; ++round) {
        auto degree = uniform_int_distribution(1u, 7u)(rand);
        vector<Permutation> generators;
        for (auto n = uniform_int_distribution(1, 3)(rand); n > 0; --n) {
            Permutation p(degree);
            std::iota(p.begin(), p.end(), 0u);
            // move only some of the points, or this is nearly always everything
            auto moved = uniform_int_distribution(1u, degree)(rand);
            std::shuffle(p.begin() + uniform_int_distribution(0u, degree - moved)(rand), p.end(), rand);
            generators.push_back(p);
        }

        Permutation identity(degree);
        std::iota(identity.begin(), identity.end(), 0u);
        set<Permutation> elements{identity};
        vector<Permutation> todo{identity};
        while (! todo.empty()) {
            auto e = todo.back();
            todo.pop_back();
            for (auto & g : generators) {
                auto next = e;
                for (auto & i : next)
                    i = g[i];
                if (elements.insert(next).second)
                    todo.push_back(next);
            }
        }

        PermutationGroup group{degree, generators, 0};
        was_incomplete += group.order() != loooong{static_cast<unsigned long>(elements.size())};
        group.complete();
        REQUIRE(group.order() == loooong{static_cast<unsigned long>(elements.size())});

        vector<unsigned> fixed;
        for (unsigned i = 0; i < 3; ++i) {
            fixed.push_back(uniform_int_distribution(0u, degree - 1)(rand));
            group = group.stabiliser(fixed.back());
            auto expected = std::count_if(elements.begin(), elements.end(), [&](const Permutation & e) {
                return std::all_of(fixed.begin(), fixed.end(), [&](unsigned f) { return e[f] == f; });
            });
            REQUIRE(group.order() == loooong{static_cast<unsigned long>(expected)});
        }
    }
    CHECK(was_incomplete > 50);

    // All of the permutations of 30 points, from a transposition and a rotation.
    const unsigned size = 30;
    Permutation swap(size), rotate(size);
    std::iota(swap.begin(), swap.end(), 0u);
    std::swap(swap[0], swap[1]);
    for (unsigned i = 0; i < size; ++i)
        rotate[i] = (i + 1) % size;
    PermutationGroup group{size, {swap, rotate}, 0};
    group.complete();
    loooong factorial{1};
    for (unsigned i = 2; i <= size; ++i)
        factorial *= loooong{static_cast<unsigned long>(i)};
    CHECK(group.order() == factorial);
}

TEST_CASE("what is not an automorphism")
{
    InputGraph path{3, false, false};
    path.add_edge(0, 1);
    path.add_edge(1, 2);
    CHECK(is_automorphism(path, {2, 1, 0}));
    CHECK_FALSE(is_automorphism(path, {1, 0, 2}));
    CHECK_FALSE(is_automorphism(path, {2, 1}));
    CHECK_FALSE(is_automorphism(path, {1, 1, 1}));
    CHECK_FALSE(is_automorphism(path, {2, 1, 3}));

    InputGraph looped{2, false, false};
    looped.add_edge(0, 0);
    CHECK_FALSE(is_automorphism(looped, {1, 0}));

    InputGraph arc{2, false, false, true};
    arc.add_directed_edge(0, 1, "");
    CHECK_FALSE(is_automorphism(arc, {1, 0}));
}

// Going from one exact stabiliser to the next took 12 seconds for this.
TEST_CASE("the chain of orbits for a large complete graph")
{
    const int size = 100;
    InputGraph graph{size, false, false};
    for (int v = 0; v < size; ++v)
        for (int w = v + 1; w < size; ++w)
            graph.add_edge(v, w);

    auto chain = orbits_in_stabiliser_chain(graph);
    REQUIRE(chain.size() == size - 1);
    for (int v = 0; v < size - 1; ++v) {
        CHECK(chain[v].vertex == unsigned(v));
        CHECK(chain[v].others.size() == unsigned(size - 1 - v));
    }
}
