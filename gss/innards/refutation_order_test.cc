#include <gss/innards/proof.hh>
#include <gss/innards/refutation_order.hh>

#include <catch2/catch_test_macros.hpp>

#include <sstream>
#include <string>
#include <vector>

using namespace gss;
using namespace gss::innards;

using std::string;
using std::stringstream;
using std::vector;

namespace
{
    // What these steps become, without the order that is put before them.
    auto rewritten(const RefutationOrder & order, const string & steps, long model_constraints) -> string
    {
        stringstream in{steps}, out;
        order.write_proof(in, model_constraints, out);
        auto result = out.str();
        string last_line_of_order = "load_order refuted";
        auto pos = result.find(last_line_of_order);
        return pos == string::npos ? result : result.substr(result.find('\n', pos) + 1);
    }
}

TEST_CASE("a proof that uses no images is unchanged")
{
    RefutationOrder order;
    string steps = "% hello\npol 1 12 + ;\nanything at all 12 ;\n";
    CHECK(rewritten(order, steps, 10) == steps);
}

TEST_CASE("constraints derived in the proof are renumbered, and nothing else is")
{
    // three lines to define the first cube, and two for the second
    RefutationOrder order;
    CHECK(order.add_cube({"a_1", "b_2"}) == 1);
    CHECK(order.add_cube({"c_3"}) == 2);

    auto check = [&](const string & before, const string & after) {
        CHECK(rewritten(order, before + "\n", 10) == after + "\n");
    };

    // only those not in the model
    check("pol 9 10 + 11 + ;", "pol 9 10 + 16 + ;");
    // multipliers and divisors are not constraints, whatever their size
    check("pol 11 12 * 13 + 14 d s ;", "pol 16 12 * 18 + 14 d s ;");
    check("@label pol 11 @other + x12_13 + ;", "@label pol 16 @other + x12_13 + ;");
    // in a constraint, a number is a coefficient or a degree, until the hints
    check("rup 12 ~x1_12 1 x2_13 >= 14 ;", "rup 12 ~x1_12 1 x2_13 >= 14 ;");
    check("rup 12 ~x1_12 >= 14 : 12 @label ~ -1 3 ;", "rup 12 ~x1_12 >= 14 : 17 @label ~ -1 3 ;");
    check("@label ia 1 x1_1 >= 11 : 11 ;", "@label ia 1 x1_1 >= 11 : 16 ;");
    check("del id 11 20 ;", "del id 16 25 ;");
    check("core id 11 ;", "core id 16 ;");
    // levels, comments and solutions have no constraints in them
    check("setlvl 12;", "setlvl 12;");
    check("wiplvl 12;", "wiplvl 12;");
    check("% [12] guessing 13=14", "% [12] guessing 13=14");
    check("sol x12_13;", "sol x12_13;");
    check("conclusion UNSAT : -1;", "conclusion UNSAT : -1;");

    CHECK_THROWS_AS(rewritten(order, "red 1 x1 >= 1 : x1 -> 1 ;\n", 10), ProofError);
    CHECK_THROWS_AS(rewritten(order, "del range 11 12 ;\n", 10), ProofError);
}

TEST_CASE("a witness mentions every later cube, including those refuted after it")
{
    RefutationOrder order;
    order.add_cube({"a_1"});
    order.add_cube({"a_2"});
    auto step = order.line_for_image(2, "1 ~xb_2 >= 1", "xa_2 -> xb_2 xb_2 -> xa_2");
    order.add_cube({"a_3"});
    CHECK(rewritten(order, step + "\n", 10) ==
        "dom 1 ~xb_2 >= 1 : xa_2 -> xb_2 xb_2 -> xa_2 d2 -> 1 d3 -> 0 s2 -> 1 s3 -> 1 ;\n");
}
