#include <gss/counting_statement.hh>
#include <gss/counting_statement_sample.hh>
#include <gss/innards/sampling.hh>

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace gss;
using namespace gss::innards;

using std::map;
using std::set;
using std::string;
using std::stringstream;
using std::vector;

namespace
{
    // Whether these are plausible as draws from a uniform choice of this many outcomes: the
    // chi-squared statistic is within six standard deviations of what it should be. The seeds
    // are fixed, so this does not fail by chance.
    template <typename T_>
    auto looks_uniform(const map<T_, int> & seen, unsigned outcomes) -> bool
    {
        double draws = 0, squares = 0;
        for (auto & [_, n] : seen) {
            draws += n;
            squares += double(n) * n;
        }
        double statistic = squares * outcomes / draws - draws;
        double degrees = outcomes - 1;
        return seen.size() == outcomes && std::abs(statistic - degrees) < 6 * std::sqrt(2 * degrees);
    }

    auto read(const string & text) -> CountingStatement
    {
        stringstream in{text};
        return read_counting_statement(in);
    }

    // every object, by number
    auto objects(const CountingStatement & statement) -> vector<vector<int>>
    {
        CountingStatementObjects by_number{statement};
        vector<vector<int>> result;
        for (loooong i = 0; i < statement.nodes.at(statement.root).count; ++i)
            result.push_back(by_number.object(i));
        return result;
    }

    // Variable 0 chooses between two products: either 1 and 2 take different values from three,
    // and 3 takes either of two, or 1 and 2 are fixed, and 3 is as before.
    const string shared_statement = "((version 1) (domain 2 4 4 2) (nodes"
                                    " (0 1 cube (0 0)) (1 1 cube (0 1) (1 3) (2 0)) (2 6 distinct (1 2) (0 1 3))"
                                    " (3 1 cube (3 0)) (4 1 cube (3 1)) (5 2 or 3 4)"
                                    " (6 12 and 0 2 5) (7 2 and 1 5) (8 14 or 6 7)) (root 8))";
}

TEST_CASE("sampling numbers are the same on every platform")
{
    SamplingNumbers numbers{1234};
    vector<unsigned long long> small;
    for (int i = 0; i < 6; ++i)
        small.push_back(numbers.below(1000));
    stringstream large;
    large << numbers.below(loooong{1'000'000'000'000'000'000l} * loooong{1'000'000'000'000'000'000l});
    stringstream distinct;
    for (auto & n : numbers.distinct_below(20, 6))
        distinct << n << " ";
    CHECK(small == vector<unsigned long long>{472, 18, 550, 934, 375, 817});
    CHECK(large.str() == "997644753188300611192984519278722126");
    CHECK(distinct.str() == "7 6 4 1 17 2 ");
}

TEST_CASE("sampling numbers are uniform")
{
    for (unsigned bound : {1u, 2u, 3u, 7u, 32u, 33u, 100u}) {
        INFO("bound " << bound);
        SamplingNumbers numbers{bound};
        map<unsigned long long, int> seen;
        map<loooong, int> seen_big;
        for (unsigned i = 0; i < 1000 * bound; ++i) {
            ++seen[numbers.below(bound)];
            ++seen_big[numbers.below(loooong{(unsigned long)bound})];
        }
        CHECK(seen.rbegin()->first == bound - 1);
        CHECK(seen_big.rbegin()->first == loooong{(unsigned long)(bound - 1)});
        if (bound > 1) {
            CHECK(looks_uniform(seen, bound));
            CHECK(looks_uniform(seen_big, bound));
        }
    }

    // Bounds where taking a remainder would be badly biased, by which third of the range it is in.
    const auto third = 1ull << 62;
    const auto big_third = loooong{(unsigned long)third} * loooong{(unsigned long)third};
    SamplingNumbers numbers{99};
    map<unsigned long long, int> seen;
    map<loooong, int> seen_big;
    for (unsigned i = 0; i < 3000; ++i) {
        ++seen[numbers.below(3 * third) / third];
        ++seen_big[numbers.below(loooong{3} * big_third) / big_third];
    }
    CHECK(looks_uniform(seen, 3));
    CHECK(looks_uniform(seen_big, 3));
}

TEST_CASE("every ordered choice of distinct numbers is equally likely")
{
    SamplingNumbers numbers{7};
    map<vector<loooong>, int> seen;
    for (int i = 0; i < 60'000; ++i)
        ++seen[numbers.distinct_below(5, 3)];
    CHECK(looks_uniform(seen, 60));

    // none, all, and more than there are
    CHECK(numbers.distinct_below(5, 0).empty());
    CHECK(numbers.distinct_below(0, 5).empty());
    for (auto how_many : {5ull, 6ull, ~0ull}) {
        auto all = numbers.distinct_below(5, how_many);
        CHECK(all.size() == 5);
        CHECK(set<loooong>(all.begin(), all.end()).size() == 5);
        CHECK(*std::max_element(all.begin(), all.end()) == loooong{4});
    }
}

TEST_CASE("every ordered choice from a stream is equally likely")
{
    map<vector<int>, int> seen;
    for (int seed = 0; seed < 60'000; ++seed) {
        Reservoir<int> reservoir{3, (unsigned long long)seed};
        for (int i = 0; i < 5; ++i)
            reservoir.add([&] { return i; });
        ++seen[reservoir.take()];
    }
    CHECK(looks_uniform(seen, 60));

    for (auto how_many : {0ull, 4ull, 5ull, ~0ull}) {
        Reservoir<int> reservoir{how_many, 1};
        for (int i = 0; i < 5; ++i)
            reservoir.add([&] { return i; });
        auto sample = reservoir.take();
        CHECK(sample.size() == std::min(how_many, 5ull));
        CHECK(set<int>(sample.begin(), sample.end()).size() == sample.size());
    }
}

TEST_CASE("each object of a statement has one number")
{
    auto statement = read(shared_statement);
    set<vector<int>> expected;
    for (int d : {0, 1}) {
        for (int b : {0, 1, 3})
            for (int c : {0, 1, 3})
                if (b != c)
                    expected.insert({0, b, c, d});
        expected.insert({1, 3, 0, d});
    }
    auto got = objects(statement);
    CHECK(got.size() == 14);
    CHECK(set<vector<int>>(got.begin(), got.end()) == expected);

    CountingStatementObjects by_number{statement};
    CHECK_THROWS_AS(by_number.object(14), CountingStatementError);
    CHECK_THROWS_AS(by_number.object(-1), CountingStatementError);

    // objects are what is counted, even where two give the same assignment
    CHECK(objects(read("((version 1) (domain 2) (nodes (0 1 cube (0 0)) (1 1 cube (0 0)) (2 2 or 0 1)) (root 2))")) == vector<vector<int>>{{0}, {0}});

    // no variables at all still has its one object
    CHECK(objects(read("((version 1) (domain) (nodes (0 1 cube)) (root 0))")) == vector<vector<int>>{{}});
}

TEST_CASE("sampling a statement")
{
    auto statement = read(shared_statement);
    auto all = objects(statement);
    map<set<vector<int>>, int> seen;
    for (int seed = 0; seed < 91'000; ++seed) {
        auto sample = sample_counting_statement(statement, 2, seed);
        ++seen[set<vector<int>>(sample.begin(), sample.end())];
    }
    CHECK(looks_uniform(seen, 14 * 13 / 2));

    CHECK(sample_counting_statement(statement, 0, 1).empty());
    CHECK(sample_counting_statement(statement, 10, 1) == sample_counting_statement(statement, 10, 1));
    CHECK(sample_counting_statement(statement, 10, 1) != sample_counting_statement(statement, 10, 2));
    auto everything = sample_counting_statement(statement, 1000, 1);
    std::sort(everything.begin(), everything.end());
    std::sort(all.begin(), all.end());
    CHECK(everything == all);
}

TEST_CASE("sampling a statement with a count of thousands of bits")
{
    // 700 variables over ten values each: every value should turn up about as often
    stringstream text;
    text << "((version 1) (domain";
    for (int u = 0; u < 700; ++u)
        text << " 10";
    text << ") (nodes";
    for (int t = 0; t < 10; ++t)
        text << " (" << t << " 1 cube (0 " << t << "))";
    text << " (10 10 or 0 1 2 3 4 5 6 7 8 9)";
    for (int u = 1; u < 700; ++u) {
        text << " (" << 10 + u << " 10 distinct (" << u << ") (0 1 2 3 4 5 6 7 8 9))";
    }
    text << " (710 1" << string(700, '0') << " and";
    for (int u = 0; u < 700; ++u)
        text << " " << 10 + u;
    text << ")) (root 710))";
    auto statement = read(text.str());

    auto sample = sample_counting_statement(statement, 50, 3);
    CHECK(set<vector<int>>(sample.begin(), sample.end()).size() == 50);
    map<int, int> seen;
    for (auto & s : sample)
        for (auto & v : s)
            ++seen[v];
    CHECK(looks_uniform(seen, 10));
}
