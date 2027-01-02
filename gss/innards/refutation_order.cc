#include <gss/innards/proof.hh>
#include <gss/innards/refutation_order.hh>

#include <cctype>
#include <istream>
#include <ostream>
#include <string_view>
#include <utility>

using namespace gss;
using namespace gss::innards;

using std::getline;
using std::istream;
using std::move;
using std::ostream;
using std::string;
using std::string_view;
using std::to_string;
using std::vector;

namespace
{
    // What line_for_image begins with, which is not a VeriPB rule.
    constexpr string_view image_rule = "image ";

    auto starts_with_digit(string_view token) -> bool
    {
        return ! token.empty() && std::isdigit(static_cast<unsigned char>(token[0]));
    }

    // The next token at or after here, moving past it. A semicolon is always a token.
    auto next_token(const string & line, std::size_t & pos) -> string_view
    {
        while (pos < line.size() && ' ' == line[pos])
            ++pos;
        auto start = pos;
        if (pos < line.size() && ';' == line[pos])
            ++pos;
        else
            while (pos < line.size() && ' ' != line[pos] && ';' != line[pos])
                ++pos;
        return string_view{line}.substr(start, pos - start);
    }

    // Write a line with every number that is a constraint derived in the proof moved along by
    // this many. Which numbers are constraints depends on the rule. A rule that is not
    // expected here is an error, since its numbers could be misread.
    auto write_renumbered(const string & line, long model_constraints, long by, ostream & out) -> void
    {
        std::size_t pos = 0;
        auto rule = next_token(line, pos);
        if (rule.starts_with('@'))
            rule = next_token(line, pos);

        bool in_citations = false, is_pol = false;
        if ("pol" == rule)
            in_citations = is_pol = true;
        else if ("del" == rule || "core" == rule) {
            if ("id" != next_token(line, pos))
                throw ProofError{"cannot renumber '" + line + "'"};
            in_citations = true;
        }
        else if ("rup" != rule && "ia" != rule) {
            if (! rule.empty() && ! rule.starts_with('%') && "setlvl" != rule && "wiplvl" != rule && "a" != rule &&
                "sol" != rule && "output" != rule && "conclusion" != rule && "end" != rule)
                throw ProofError{"cannot renumber '" + line + "'"};
            out << line << '\n';
            return;
        }

        out << string_view{line}.substr(0, pos);
        for (auto token = next_token(line, pos); ! token.empty(); token = next_token(line, pos)) {
            out << ' ';
            if (":" == token)
                in_citations = true;
            bool is_constraint = in_citations && starts_with_digit(token);
            if (is_constraint && is_pol) {
                // a number that the next thing multiplies or divides by is only a number
                auto ahead = pos;
                auto next = next_token(line, ahead);
                is_constraint = "*" != next && "d" != next;
            }
            if (is_constraint) {
                auto number = std::stol(string{token});
                out << (number > model_constraints ? number + by : number);
            }
            else
                out << token;
        }
        out << '\n';
    }
}

auto RefutationOrder::add_cube(vector<string> variables) -> int
{
    _cubes.push_back(move(variables));
    return int(_cubes.size());
}

auto RefutationOrder::lines_for_refuted(int cube) const -> vector<string>
{
    return {"rup 1 ~d" + to_string(cube) + " >= 1 ;", "rup 1 ~s" + to_string(cube) + " >= 1 ;"};
}

auto RefutationOrder::line_for_image(int cube, const string & constraint, const string & witness) const -> string
{
    return string{image_rule} + to_string(cube) + " " + constraint + " : " + witness;
}

auto RefutationOrder::write_proof(istream & steps, long model_constraints, ostream & proof) const -> void
{
    if (_cubes.empty()) {
        for (string line; getline(steps, line);)
            proof << line << '\n';
        return;
    }

    // d<i> implies that we are in cube i, and s<i> that we are in one of cubes 1 to i. Only these
    // directions are needed.
    long added = 0;
    for (std::size_t i = 1; i <= _cubes.size(); ++i) {
        for (auto & x : _cubes[i - 1]) {
            proof << "red 1 ~d" << i << " 1 x" << x << " >= 1 : d" << i << " -> 0 ;\n";
            ++added;
        }
        proof << "red 1 ~s" << i << " 1 d" << i;
        if (i > 1)
            proof << " 1 s" << (i - 1);
        proof << " >= 1 : s" << i << " -> 0 ;\n";
        ++added;
    }
    proof << "core range " << (model_constraints + 1) << " " << (model_constraints + added + 1) << " ;\n";

    auto all = [&](const string & prefix) {
        for (std::size_t i = 1; i <= _cubes.size(); ++i)
            proof << " " << prefix << i;
        proof << " ;\n";
    };
    proof << "def_order refuted\nvars\nleft";
    all("u");
    proof << "right";
    all("v");
    proof << "aux ;\nend ;\ndef\n";
    for (std::size_t i = 1; i <= _cubes.size(); ++i)
        proof << "1 u" << i << " 1 ~v" << i << " >= 1 ;\n";
    proof << "end ;\ntransitivity\nvars\nfresh_right";
    all("w");
    proof << "end ;\nproof\n";
    for (std::size_t i = 1; i <= _cubes.size(); ++i)
        proof << "proofgoal #" << i << "\nrup >= 1 ;\nqed : -1 ;\n";
    proof << "qed ;\nend ;\nend ;\nload_order refuted";
    all("s");

    for (string line; getline(steps, line);) {
        if (! line.starts_with(image_rule)) {
            write_renumbered(line, model_constraints, added, proof);
            continue;
        }

        // What the witness says about the cubes: we are now in this one, and so in one of those
        // up to every later one, but not in any later one itself. The last is always allowed,
        // and the definitions are in the core, so the witness has to satisfy them.
        std::size_t rest = 0;
        auto cube = std::stoul(line.substr(image_rule.size()), &rest);
        proof << "dom" << string_view{line}.substr(image_rule.size() + rest) << " d" << cube << " -> 1";
        for (auto j = cube + 1; j <= _cubes.size(); ++j)
            proof << " d" << j << " -> 0";
        for (auto j = cube; j <= _cubes.size(); ++j)
            proof << " s" << j << " -> 1";
        proof << " ;\n";
    }
}
