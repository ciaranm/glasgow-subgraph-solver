#include <gss/counting_statement_sample.hh>
#include <gss/innards/sampling.hh>

#include <algorithm>
#include <utility>

using namespace gss;
using namespace gss::innards;

using std::pair;
using std::vector;

namespace
{
    // What is left of number after taking off a digit in this base, which is returned.
    auto take_digit(loooong & number, const loooong & base) -> loooong
    {
        loooong digit;
        mpz_tdiv_qr(number.raw(), digit.raw(), number.raw(), base.raw());
        return digit;
    }
}

CountingStatementObjects::CountingStatementObjects(const CountingStatement & statement) :
    _statement(statement),
    _totals(statement.nodes.size())
{
}

auto CountingStatementObjects::object(const loooong & number) -> vector<int>
{
    auto & nodes = _statement.nodes;
    if (number < loooong{0} || number >= nodes.at(_statement.root).count)
        throw CountingStatementError{"there is no such object"};

    vector<int> result(_statement.domain_sizes.size(), -1);
    vector<pair<int, loooong>> todo;
    todo.emplace_back(_statement.root, number);
    while (! todo.empty()) {
        auto [id, left] = todo.back();
        todo.pop_back();
        auto & node = nodes.at(id);
        switch (node.kind) {
        case CountingNodeKind::Cube:
            for (auto & [variable, value] : node.assignment)
                result.at(variable) = value;
            break;

        case CountingNodeKind::And:
            // one object of each child, so one digit for each, in base its count
            for (auto & c : node.children) {
                auto digit = take_digit(left, nodes.at(c).count);
                todo.emplace_back(c, std::move(digit));
            }
            break;

        case CountingNodeKind::Or: {
            // the first child's objects, then the second's, and so on
            auto & totals = _totals.at(id);
            if (totals.empty()) {
                loooong total{0};
                for (auto & c : node.children) {
                    total += nodes.at(c).count;
                    totals.push_back(total);
                }
            }
            auto where = std::upper_bound(totals.begin(), totals.end(), left) - totals.begin();
            if (where > 0)
                left -= totals[where - 1];
            todo.emplace_back(node.children.at(where), std::move(left));
        } break;

        case CountingNodeKind::Distinct: {
            // which of the values that are left each variable takes, again one digit each
            auto values = node.values;
            for (auto & variable : node.variables) {
                auto digit = take_digit(left, loooong{(unsigned long)values.size()});
                auto where = values.begin() + mpz_get_ui(digit.raw());
                result.at(variable) = *where;
                values.erase(where);
            }
        } break;
        }
    }

    if (std::count(result.begin(), result.end(), -1))
        throw CountingStatementError{"the root does not give every variable a value"};
    return result;
}

auto gss::sample_counting_statement(const CountingStatement & statement, unsigned long long how_many, unsigned long long seed)
    -> vector<vector<int>>
{
    CountingStatementObjects objects{statement};
    SamplingNumbers numbers{seed};
    vector<vector<int>> result;
    for (auto & number : numbers.distinct_below(statement.nodes.at(statement.root).count, how_many))
        result.push_back(objects.object(number));
    return result;
}
