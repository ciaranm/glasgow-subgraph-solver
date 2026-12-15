#include <gss/configuration.hh>
#include <gss/formats/csv.hh>
#include <gss/homomorphism.hh>
#include <gss/loooong.hh>
#include <gss/sip_decomposer.hh>

#include <catch2/catch_test_macros.hpp>

#include <memory>
#include <sstream>

using namespace gss;

using std::make_shared;
using std::make_unique;
using std::stringstream;

using std::chrono::operator""s;

namespace
{
    auto make_params() -> HomomorphismParams
    {
        HomomorphismParams params;
        params.timeout = make_shared<Timeout>(0s);
        params.restarts_schedule = make_unique<NoRestartsSchedule>();
        params.count_solutions = true;
        return params;
    }

    auto csv(const char * text) -> InputGraph
    {
        return read_csv(stringstream{text}, "g");
    }
}

// ---------------------------------------------------------------------------
// Induced vs non-induced
// ---------------------------------------------------------------------------

TEST_CASE("induced mapping must preserve non-edges")
{
    auto p3 = csv("a,b\nb,c\n"); // path a-b-c (a-c is a non-edge)
    auto k3 = csv("1,2\n2,3\n1,3\n"); // triangle (no non-edges)

    SECTION("non-induced: all six injective placements work")
    {
        auto params = make_params();
        CHECK(solve_homomorphism_problem(p3, k3, params).solution_count == 6);
    }

    SECTION("induced: the pattern non-edge cannot be realised in a triangle")
    {
        auto params = make_params();
        params.induced = true;
        CHECK(solve_homomorphism_problem(p3, k3, params).solution_count == 0);
    }
}

TEST_CASE("induced mapping into a graph that has non-edges")
{
    auto two_isolated = csv("a,\nb,\n"); // two vertices, no edge
    auto p3 = csv("1,2\n2,3\n"); // path: only non-adjacent pair is {1,3}

    SECTION("non-induced: any two distinct targets")
    {
        auto params = make_params();
        CHECK(solve_homomorphism_problem(two_isolated, p3, params).solution_count == 6);
    }

    SECTION("induced: only the non-adjacent target pair")
    {
        auto params = make_params();
        params.induced = true;
        CHECK(solve_homomorphism_problem(two_isolated, p3, params).solution_count == 2);
    }
}

// ---------------------------------------------------------------------------
// Injectivity modes
// ---------------------------------------------------------------------------

TEST_CASE("injectivity modes on a path-into-triangle")
{
    auto p4 = csv("a,b\nb,c\nc,d\n"); // path a-b-c-d
    auto k3 = csv("1,2\n2,3\n1,3\n"); // triangle

    SECTION("injective is impossible (four vertices into three)")
    {
        auto params = make_params();
        params.injectivity = Injectivity::Injective;
        CHECK(solve_homomorphism_problem(p4, k3, params).solution_count == 0);
    }

    SECTION("locally injective: neighbours stay distinct")
    {
        auto params = make_params();
        params.injectivity = Injectivity::LocallyInjective;
        CHECK(solve_homomorphism_problem(p4, k3, params).solution_count == 6);
    }

    SECTION("non-injective: every length-three walk")
    {
        auto params = make_params();
        params.injectivity = Injectivity::NonInjective;
        CHECK(solve_homomorphism_problem(p4, k3, params).solution_count == 24);
    }
}

// ---------------------------------------------------------------------------
// Directed
// ---------------------------------------------------------------------------

TEST_CASE("directed edges must be mapped respecting orientation")
{
    auto arc = csv("a>b\n"); // single directed edge a -> b
    auto dipath = csv("1>2\n2>3\n"); // directed path 1 -> 2 -> 3

    auto params = make_params();
    // a->b can land on 1->2 or 2->3, but not against an orientation.
    CHECK(solve_homomorphism_problem(arc, dipath, params).solution_count == 2);
}

// The k4 supplemental graph marks a pair of adjacent vertices that sit in a 4-clique, which
// is an undirected notion: its builder looks at one orientation of each pair, picked by
// vertex numbering, and then asserts the relation symmetrically. On a directed instance that
// deletes solutions, so the graph is not built there at all (issue #97).
TEST_CASE("the k4 filter does not delete solutions on a directed instance")
{
    auto pattern = csv("0>3\n1>0\n1>2\n1>3\n2>0\n3>0\n3>2\n");
    auto target = csv("0>1\n0>2\n0>3\n1>3\n2>1\n3>1\n3>2\n");

    auto without = make_params();
    without.no_supplementals = true;
    without.no_nds = true;
    auto baseline = solve_homomorphism_problem(pattern, target, without).solution_count;
    REQUIRE(baseline == 1);

    auto with = make_params();
    with.k4 = true;
    with.number_of_exact_path_graphs = 0; // so that k4 is the only supplemental graph
    with.no_nds = true;
    CHECK(solve_homomorphism_problem(pattern, target, with).solution_count == baseline);
}

// A target self-loop is an edge like any other, and two adjacent pattern vertices may be
// mapped onto it once injectivity is dropped. The directed and edge-labelled propagation
// paths read the forward and reverse target rows, which were left with no loops in them,
// so on those paths no pattern edge could reach a loop at all (issue #95).
TEST_CASE("a pattern edge can be mapped onto a target self-loop")
{
    auto params = make_params();
    params.injectivity = Injectivity::NonInjective;

    SECTION("undirected and unlabelled: the path that always worked")
    {
        CHECK(solve_homomorphism_problem(csv("a,b\n"), csv("1,1\n"), params).solution_count == 1);
    }

    SECTION("directed")
    {
        CHECK(solve_homomorphism_problem(csv("a>b\n"), csv("1>1\n"), params).solution_count == 1);
    }

    SECTION("edge-labelled, which takes the directed path too")
    {
        CHECK(solve_homomorphism_problem(csv("a,b,x\n"), csv("1,1,x\n"), params).solution_count == 1);
        CHECK(solve_homomorphism_problem(csv("a,b,x\n"), csv("1,1,y\n"), params).solution_count == 0);
    }
}

// Local injectivity asks that the images of a pattern vertex's out-neighbours be distinct --
// what verify_homomorphism and the proof encoding both mean by it. Intersecting two
// adjacency rows instead asks whether the two vertices share a *successor*, which on a
// directed pattern is an unrelated question, and was wrong in both directions (issue #96).
TEST_CASE("local injectivity on a directed pattern")
{
    auto params = make_params();
    params.injectivity = Injectivity::LocallyInjective;

    SECTION("two arcs into the same vertex may come from the same source")
    {
        // a -> c and b -> c: nothing points at both a and b, so a and b may share an image
        CHECK(solve_homomorphism_problem(csv("a>c\nb>c\n"), csv("1>2\n"), params).solution_count == 1);
    }

    SECTION("a self-loop puts a vertex into its own out-neighbourhood")
    {
        // a -> a and a -> b, so a and b are both out-neighbours of a and cannot collide
        CHECK(solve_homomorphism_problem(csv("a>a\na>b\n"), csv("1>1\n"), params).solution_count == 0);
    }
}

// The clique shortcut hands the target to the clique solver, which has no notion of edge
// direction and would hold a "clique" together with one-way arcs (issue #93). It only fires
// in decision mode, so this checks satisfiability rather than a count.
TEST_CASE("clique detection does not fire on directed graphs")
{
    auto digon = csv("a>b\nb>a\n"); // the complete digraph on two vertices
    auto transitive_triangle = csv("1>2\n2>3\n1>3\n"); // no arc goes back

    auto params = make_params();
    params.count_solutions = false; // decision mode: where the shortcut lives
    REQUIRE(params.clique_detection);
    CHECK(solve_homomorphism_problem(digon, transitive_triangle, params).mapping.empty());
}

// The clique reduction looks for k pairwise-adjacent -- hence distinct -- target vertices, so
// it needs the mapping to be forced injective. Both ends of an edge may sit on one self-loop
// locally injectively, since each end has only the other as a neighbour (issue #94).
TEST_CASE("clique detection does not fire when a loop can collapse the pattern")
{
    auto edge = csv("a,b\n"); // K_2, which is a clique
    auto oneloop = csv("1,1\n");

    auto params = make_params();
    params.count_solutions = false; // decision mode: where the shortcut lives
    params.injectivity = Injectivity::LocallyInjective;
    CHECK(! solve_homomorphism_problem(edge, oneloop, params).mapping.empty());
}

// ---------------------------------------------------------------------------
// Labels
// ---------------------------------------------------------------------------

TEST_CASE("vertex labels constrain the mapping")
{
    auto one_red = csv("a,,red\n"); // single vertex labelled red
    auto red_and_blue = csv("1,,red\n2,,blue\n");

    auto params = make_params();
    // The lone pattern vertex can only sit on the red target.
    CHECK(solve_homomorphism_problem(one_red, red_and_blue, params).solution_count == 1);
}

TEST_CASE("edge labels constrain the mapping")
{
    auto labelled_edge = csv("a,b,x\n"); // edge a-b with label x
    auto two_labels = csv("1,2,x\n2,3,y\n"); // edge 1-2 labelled x, 2-3 labelled y

    auto params = make_params();
    // a-b can only map onto the x-labelled edge, in either direction.
    CHECK(solve_homomorphism_problem(labelled_edge, two_labels, params).solution_count == 2);
}

// A self-loop is an edge, so its label has to match like any other edge's. This is the one
// edge label the searcher's label check cannot see: loops are stripped out of the adjacency
// rows, and forward checking only ever compares a pair of distinct pattern vertices, so it
// is the loop-compatibility check that has to do it (issue #92).
TEST_CASE("edge labels on self-loops constrain the mapping")
{
    auto red_loop = csv("a,a,red\n");

    auto params = make_params();
    CHECK(solve_homomorphism_problem(red_loop, csv("1,1,blue\n"), params).solution_count == 0);
    CHECK(solve_homomorphism_problem(red_loop, csv("1,1,red\n"), params).solution_count == 1);
}

// ---------------------------------------------------------------------------
// Clique-size constraints
// ---------------------------------------------------------------------------

// The clique-size filter (--cliques) maps a pattern vertex in a k-clique only to a target
// vertex in a k-clique, which needs the k pattern vertices to reach k distinct targets.
// Injectivity gives that, and so -- on the original graph pair only -- does a loopless
// target, since collapsing two adjacent vertices would need a self-loop on the image. Both
// arguments had been taken for granted rather than checked, so the filter silently deleted
// solutions in the two cases below (issue #91).
TEST_CASE("clique-size constraints do not change the solution count")
{
    SECTION("non-injective into a target with a loop")
    {
        auto edge = csv("a,b\n");
        auto oneloop = csv("1,1\n"); // one vertex, self-loop

        auto params = make_params();
        params.injectivity = Injectivity::NonInjective;
        params.clique_size_constraints = true;
        // both pattern vertices onto the loop
        CHECK(solve_homomorphism_problem(edge, oneloop, params).solution_count == 1);
    }

    SECTION("non-injective with clique sizes on the supplemental graphs, no loops anywhere")
    {
        auto star = csv("b,a\nb,c\nb,d\n"); // K_{1,3}, centre b
        auto edge = csv("1,2\n");

        auto params = make_params();
        params.injectivity = Injectivity::NonInjective;
        params.clique_size_constraints = true;
        params.clique_size_constraints_on_supplementals = true;
        // the three leaves are a triangle in the pattern's distance-2 graph, but they may
        // legitimately share an image: centre on either end of the edge, leaves on the other
        CHECK(solve_homomorphism_problem(star, edge, params).solution_count == 2);
    }

    SECTION("injective: the filter still fires, and still counts the same")
    {
        auto triangle = csv("a,b\nb,c\na,c\n");
        auto triangle_and_c4 = csv("1,2\n2,3\n1,3\n4,5\n5,6\n6,7\n7,4\n");

        // supplementals and NDS off, so that what is left to prune the triangle-free half of
        // the target is the clique-size filter itself
        auto without = make_params();
        without.no_supplementals = true;
        without.no_nds = true;
        auto without_result = solve_homomorphism_problem(triangle, triangle_and_c4, without);

        auto with = make_params();
        with.no_supplementals = true;
        with.no_nds = true;
        with.clique_size_constraints = true;
        auto with_result = solve_homomorphism_problem(triangle, triangle_and_c4, with);

        CHECK(with_result.solution_count == without_result.solution_count);
        CHECK(with_result.solution_count == 6);
        CHECK(with_result.nodes < without_result.nodes);
    }
}

// ---------------------------------------------------------------------------
// Search-configuration invariants
// ---------------------------------------------------------------------------

TEST_CASE("value-ordering heuristics do not change the solution count")
{
    auto p3 = csv("a,b\nb,c\n");
    auto k3 = csv("1,2\n2,3\n1,3\n");

    for (auto heuristic : {ValueOrdering::None, ValueOrdering::Biased, ValueOrdering::Degree,
             ValueOrdering::AntiDegree, ValueOrdering::Random}) {
        auto params = make_params();
        params.value_ordering_heuristic = heuristic;
        CHECK(solve_homomorphism_problem(p3, k3, params).solution_count == 6);
    }
}

TEST_CASE("variable-ordering heuristics and value saving do not change the solution count")
{
    auto p3 = csv("a,b\nb,c\n");
    auto k3 = csv("1,2\n2,3\n1,3\n");

    for (auto heuristic : {VariableOrdering::Dom, VariableOrdering::DomWdeg})
        for (bool saving : {false, true}) {
            auto params = make_params();
            params.variable_ordering_heuristic = heuristic;
            params.value_saving = saving;
            CHECK(solve_homomorphism_problem(p3, k3, params).solution_count == 6);
        }
}

// ---------------------------------------------------------------------------
// Assumptions and branching lists, in company the randomised oracle does not cover
// ---------------------------------------------------------------------------

TEST_CASE("assumptions are respected by every way of solving")
{
    // The isolated vertex comes first, so that removing it would renumber all of the others.
    auto pattern = csv("i,\na,b\nb,c\n");
    auto target = csv("1,2\n2,3\n1,3\n3,4\n4,5\n");

    auto params = make_params();
    auto all = solve_homomorphism_problem(pattern, target, params).solution_count;

    // b to each vertex in turn partitions the solutions
    loooong total = 0;
    for (auto t : {"1", "2", "3", "4", "5"}) {
        params.assumptions = {{"b", t}};
        auto plain = solve_homomorphism_problem(pattern, target, params).solution_count;
        total += plain;

        INFO("b maps to " << t);
        CHECK(solve_sip_by_decomposition(pattern, target, params).solution_count == plain);

        auto threaded_params = make_params();
        threaded_params.n_threads = 2;
        threaded_params.restarts_schedule = make_unique<LubyRestartsSchedule>(1);
        threaded_params.assumptions = {{"b", t}};
        threaded_params.branch_first_on = {"c", "i"};
        threaded_params.branch_assigning_first = {"5", "3"};
        CHECK(solve_homomorphism_problem(pattern, target, threaded_params).solution_count == plain);
    }
    CHECK(total == all);
    CHECK(all > 0);

    SECTION("an assumption about the isolated vertex itself")
    {
        params.assumptions = {{"i", "3"}};
        // with 3 taken, only the edges 1-2 and 4-5 are left, and no path on three vertices
        CHECK(solve_homomorphism_problem(pattern, target, params).solution_count == 0);
        CHECK(solve_sip_by_decomposition(pattern, target, params).solution_count == 0);
        params.assumptions = {{"i", "5"}};
        // paths in the triangle 1-2-3 with 4 attached to 3: six, then four more through 3-4
        CHECK(solve_homomorphism_problem(pattern, target, params).solution_count == 10);
        CHECK(solve_sip_by_decomposition(pattern, target, params).solution_count == 10);
    }

    SECTION("branching lists do not stop decomposition from giving the right answer")
    {
        params.assumptions.clear();
        params.branch_first_on = {"c", "a"};
        params.branch_assigning_first = {"4"};
        CHECK(solve_sip_by_decomposition(pattern, target, params).solution_count == all);
    }
}

TEST_CASE("assumptions combine with less-than constraints")
{
    auto p3 = csv("a,b\nb,c\n");
    auto k4 = csv("1,2\n1,3\n1,4\n2,3\n2,4\n3,4\n");

    auto params = make_params();
    params.assumptions = {{"b", "2"}};
    CHECK(solve_homomorphism_problem(p3, k4, params).solution_count == 6);
    params.pattern_less_constraints = {{"a", "c"}};
    CHECK(solve_homomorphism_problem(p3, k4, params).solution_count == 3);
    params.assumptions = {{"c", "1"}};
    CHECK(solve_homomorphism_problem(p3, k4, params).solution_count == 0);
}

TEST_CASE("assumptions and branching lists name vertices the way the solver prints them")
{
    auto k3 = csv("a,b\nb,c\na,c\n");

    SECTION("a name that is not there is refused, even where the answer is already known")
    {
        // the second is smaller than the pattern
        for (auto text : {"1,2\n2,3\n1,3\n", "1,\n"}) {
            auto target = csv(text);
            auto refused = [&](auto && change) {
                auto params = make_params();
                change(params);
                CHECK_THROWS_AS(solve_homomorphism_problem(k3, target, params), UnsupportedConfiguration);
            };
            refused([](HomomorphismParams & p) { p.assumptions = {{"d", "1"}}; });
            refused([](HomomorphismParams & p) { p.assumptions = {{"a", "a"}}; });
            refused([](HomomorphismParams & p) { p.branch_first_on = {"1"}; });
            refused([](HomomorphismParams & p) { p.branch_assigning_first = {"a"}; });
        }
    }

    SECTION("a vertex with no name goes by its index, unless another has taken it")
    {
        InputGraph target{3, false, false};
        target.add_edge(0, 1);
        target.add_edge(1, 2);
        target.set_vertex_name(2, "0");

        auto edge = csv("a,b\n");
        auto params = make_params();
        params.assumptions = {{"a", "1"}};
        CHECK(solve_homomorphism_problem(edge, target, params).solution_count == 2);
        params.assumptions = {{"a", "0"}, {"b", "1"}};
        params.enumerate_callback = [&](const VertexToVertexMapping & m) {
            CHECK(m.at(0) == 2);
            return true;
        };
        CHECK(solve_homomorphism_problem(edge, target, params).solution_count == 1);
    }
}
