#include <gss/counting_statement_render.hh>

#include <algorithm>
#include <deque>
#include <iterator>
#include <map>
#include <numeric>
#include <ostream>
#include <set>
#include <sstream>
#include <utility>

using namespace gss;

using std::deque;
using std::map;
using std::ostream;
using std::ostringstream;
using std::pair;
using std::string;
using std::to_string;
using std::vector;

namespace
{
    // One alternative of a definition: a cube, times some named nodes, times some distinct
    // nodes, which are written out in place.
    struct Alternative
    {
        vector<pair<int, int>> cube;
        vector<int> names;
        vector<int> distincts;
    };

    // One factor of a product: every way of putting some variables at the same number of
    // values, every way of giving them distinct values from a larger set, or the rows of a
    // table. The values of the first two are a single row.
    struct Factor
    {
        enum class Kind
        {
            Permutation,
            Distinct,
            Table
        };

        Kind kind;
        vector<int> variables;
        vector<vector<int>> rows;
    };

    // The items, as f writes them, with something between each.
    auto join(const vector<int> & items, const std::function<string(int)> & f, const string & separator) -> string
    {
        string s;
        for (auto & i : items)
            s += (s.empty() ? "" : separator) + f(i);
        return s;
    }

    struct Renderer
    {
        const CountingStatement & statement;
        const CountingStatementNames & names;
        vector<bool> named;

        // Named nodes that are written in place after all, because their names would only be
        // mentioned once. Each has only one table in its definition.
        vector<bool> in_place;

        auto count(int node) const -> const loooong &
        {
            return statement.nodes.at(node).count;
        }

        auto name(int node) const -> string
        {
            return node == statement.root ? "root" : "n" + to_string(node);
        }

        // A node's objects, as alternatives: a named node other than the one being defined
        // is left as its name, and everything else is multiplied out. At most one child of
        // an and has more than one alternative, because any child with more than one
        // object beside another such child is named, unless it is a distinct node, which is
        // one alternative.
        auto expand(int node, bool defining) const -> vector<Alternative>
        {
            if (named[node] && ! defining)
                return {Alternative{{}, {node}, {}}};

            auto & n = statement.nodes.at(node);
            switch (n.kind) {
            case CountingNodeKind::Cube:
                return {Alternative{n.assignment, {}, {}}};

            case CountingNodeKind::Distinct:
                return {Alternative{{}, {}, {node}}};

            case CountingNodeKind::Or: {
                vector<Alternative> result;
                for (auto & c : n.children)
                    for (auto & a : expand(c, false))
                        result.push_back(std::move(a));
                return result;
            }

            case CountingNodeKind::And: {
                vector<Alternative> result{Alternative{}};
                for (auto & c : n.children) {
                    auto child = expand(c, false);
                    vector<Alternative> next;
                    for (auto & a : result)
                        for (auto & b : child) {
                            Alternative both = a;
                            both.cube.insert(both.cube.end(), b.cube.begin(), b.cube.end());
                            both.names.insert(both.names.end(), b.names.begin(), b.names.end());
                            both.distincts.insert(both.distincts.end(), b.distincts.begin(), b.distincts.end());
                            next.push_back(std::move(both));
                        }
                    result = std::move(next);
                }
                return result;
            }
            }
            return {};
        }

        // An alternative with the same variables and names as others goes in one table, with
        // a row of values each.
        struct Table
        {
            vector<int> variables;
            vector<int> names;
            vector<int> distincts;
            vector<vector<int>> rows;
        };

        // The distinct values of the rows on these columns, in order of first appearance.
        static auto projection(const vector<vector<int>> & rows, const vector<unsigned> & columns) -> vector<vector<int>>
        {
            vector<vector<int>> result;
            std::set<vector<int>> seen;
            for (auto & row : rows) {
                vector<int> p;
                for (auto & c : columns)
                    p.push_back(row[c]);
                if (seen.insert(p).second)
                    result.push_back(std::move(p));
            }
            return result;
        }

        // Splits a table's columns into blocks such that the table is exactly the product of
        // its projections onto them. Two columns go in one block if their joint projection
        // is smaller than the product of theirs; the result is used only if the sizes then
        // multiply up to the number of rows, which, with distinct rows, makes it exact.
        static auto factor_table(const vector<vector<int>> & rows, const vector<unsigned> & columns) -> vector<vector<unsigned>>
        {
            if (columns.empty())
                return {};
            auto whole = vector<vector<unsigned>>{columns};
            if (columns.size() < 2 || projection(rows, columns).size() != rows.size())
                return whole;

            vector<unsigned> block_of(columns.size());
            std::iota(block_of.begin(), block_of.end(), 0);
            auto find = [&](unsigned i) {
                while (block_of[i] != i)
                    i = block_of[i] = block_of[block_of[i]];
                return i;
            };
            vector<std::size_t> sizes;
            for (auto & c : columns)
                sizes.push_back(projection(rows, {c}).size());
            for (unsigned i = 0; i < columns.size(); ++i)
                for (unsigned j = i + 1; j < columns.size(); ++j)
                    if (find(i) != find(j) && projection(rows, {columns[i], columns[j]}).size() < sizes[i] * sizes[j])
                        block_of[find(i)] = find(j);

            map<unsigned, vector<unsigned>> blocks;
            for (unsigned i = 0; i < columns.size(); ++i)
                blocks[find(i)].push_back(columns[i]);
            vector<vector<unsigned>> result;
            loooong product{1};
            for (auto & [_, b] : blocks) {
                product *= loooong{(unsigned long)projection(rows, b).size()};
                result.push_back(b);
            }
            if (product != loooong{(unsigned long)rows.size()})
                return whole;
            return result;
        }

        // One block of a table, as every way of putting its variables at the same set of values
        // or at distinct values of a larger one, if that is what its rows are.
        auto block_factor(const Table & table, const vector<unsigned> & block) const -> Factor
        {
            auto rows = projection(table.rows, block);
            vector<int> variables;
            for (auto & c : block)
                variables.push_back(table.variables[c]);

            if (block.size() >= 2) {
                // the rows are distinct, so if each has distinct values from a set of d,
                // and there are d (d - 1) ... (d - k + 1) of them, they are all such
                std::set<int> values;
                bool distinct = true;
                for (auto & row : rows) {
                    std::set<int> in_row(row.begin(), row.end());
                    if (in_row.size() != row.size())
                        distinct = false;
                    values.insert(row.begin(), row.end());
                }
                if (distinct && distinct_count(block.size(), values.size()) == loooong{(unsigned long)rows.size()}) {
                    auto kind = values.size() == block.size() ? Factor::Kind::Permutation : Factor::Kind::Distinct;
                    return Factor{kind, std::move(variables), {vector<int>(values.begin(), values.end())}};
                }
            }

            std::sort(rows.begin(), rows.end());
            return Factor{Factor::Kind::Table, std::move(variables), std::move(rows)};
        }

        // A distinct node: a table for one variable, otherwise as a table block.
        auto distinct_factor(int node) const -> Factor
        {
            auto & n = statement.nodes.at(node);
            if (1 == n.variables.size()) {
                Factor result{Factor::Kind::Table, n.variables, {}};
                for (auto & v : n.values)
                    result.rows.push_back({v});
                return result;
            }
            return Factor{n.values.size() == n.variables.size() ? Factor::Kind::Permutation : Factor::Kind::Distinct, n.variables, {n.values}};
        }

        // "{u v} = {3 4}", "{u v} distinct in {3 4 5}", or "(u v) in {(3 4) (4 7)}", without
        // the inner brackets for one variable.
        auto factor_text(const Factor & factor) const -> string
        {
            if (Factor::Kind::Table != factor.kind)
                return "{" + join(factor.variables, names.variable, " ") + (Factor::Kind::Permutation == factor.kind ? "} = {" : "} distinct in {") + join(factor.rows.front(), names.value, " ") + "}";

            auto tuple = [&](const vector<int> & items, auto && f) {
                return 1 == items.size() ? join(items, f, " ") : "(" + join(items, f, " ") + ")";
            };
            string text = tuple(factor.variables, names.variable) + " in {";
            for (unsigned r = 0; r < factor.rows.size(); ++r)
                text += (0 == r ? "" : " ") + tuple(factor.rows[r], names.value);
            return text + "}";
        }

        // A node's alternatives, with what every one of them assigns alike taken out.
        struct Definition
        {
            vector<pair<int, int>> common;
            vector<Table> tables;
        };

        auto define(int node) const -> Definition
        {
            auto alternatives = expand(node, true);
            for (auto & a : alternatives)
                std::sort(a.cube.begin(), a.cube.end());

            Definition result;
            auto & common = result.common;
            common = alternatives.front().cube;
            for (auto & a : alternatives) {
                vector<pair<int, int>> both;
                std::set_intersection(common.begin(), common.end(), a.cube.begin(), a.cube.end(), std::back_inserter(both));
                common = std::move(both);
            }
            if (1 == alternatives.size())
                common.clear();

            map<pair<vector<int>, pair<vector<int>, vector<int>>>, unsigned> table_of;
            for (auto & a : alternatives) {
                vector<int> variables, row;
                for (auto & assignment : a.cube)
                    if (! std::binary_search(common.begin(), common.end(), assignment)) {
                        variables.push_back(assignment.first);
                        row.push_back(assignment.second);
                    }
                std::sort(a.distincts.begin(), a.distincts.end());
                auto key = pair{variables, pair{a.names, a.distincts}};
                auto [where, inserted] = table_of.emplace(key, unsigned(result.tables.size()));
                if (inserted)
                    result.tables.push_back(Table{std::move(variables), a.names, a.distincts, {}});
                result.tables[where->second].rows.push_back(std::move(row));
            }
            return result;
        }

        // A table as a product: its fixed values, blocks for the rest, its distinct nodes, and
        // its names, with how many objects it has.
        struct Product
        {
            vector<pair<int, int>> fixed;
            vector<Factor> blocks, distincts;
            vector<int> names;
            loooong objects{1};
        };

        auto add_to_product(Product & product, const Table & table) const -> void
        {
            vector<unsigned> free;
            for (unsigned i = 0; i < table.variables.size(); ++i)
                if (std::all_of(table.rows.begin(), table.rows.end(), [&](const auto & row) { return row[i] == table.rows.front()[i]; }))
                    product.fixed.emplace_back(table.variables[i], table.rows.front()[i]);
                else
                    free.push_back(i);
            for (auto & block : factor_table(table.rows, free))
                product.blocks.push_back(block_factor(table, block));

            product.objects *= loooong{(unsigned long)table.rows.size()};
            for (auto & d : table.distincts) {
                product.distincts.push_back(distinct_factor(d));
                product.objects *= count(d);
            }
            for (auto & n : table.names)
                if (in_place[n]) {
                    auto definition = define(n);
                    product.fixed.insert(product.fixed.end(), definition.common.begin(), definition.common.end());
                    add_to_product(product, definition.tables.front());
                }
                else {
                    product.names.push_back(n);
                    product.objects *= count(n);
                }
        }

        auto product_of(const Table & table) const -> Product
        {
            Product product;
            add_to_product(product, table);
            std::sort(product.fixed.begin(), product.fixed.end());
            // no two factors have a variable in common
            auto by_first_variable = [](const Factor & a, const Factor & b) { return a.variables.front() < b.variables.front(); };
            std::sort(product.blocks.begin(), product.blocks.end(), by_first_variable);
            std::sort(product.distincts.begin(), product.distincts.end(), by_first_variable);
            return product;
        }

        auto fixed_text(const vector<pair<int, int>> & fixed) const -> string
        {
            string result;
            for (auto & [u, t] : fixed)
                result += (result.empty() ? "" : " ") + names.variable(u) + "->" + names.value(t);
            return "(" + result + ")";
        }

        // One table of alternatives, on one line.
        auto product_text(const Product & product) const -> string
        {
            vector<string> parts;
            if (! product.fixed.empty())
                parts.push_back(fixed_text(product.fixed));
            for (auto & f : product.blocks)
                parts.push_back(factor_text(f));
            for (auto & f : product.distincts)
                parts.push_back(factor_text(f));
            for (auto & n : product.names)
                parts.push_back(name(n));
            if (parts.empty())
                parts.push_back("()");
            string line;
            for (auto & p : parts)
                line += (line.empty() ? "" : " * ") + p;
            ostringstream objects_text;
            objects_text << product.objects;
            return line + "  [" + objects_text.str() + "]";
        }

        // Writes text, which starts at column start, breaking it at spaces so that lines are
        // at most about width columns, and indenting the continuations. It does not break
        // inside a tuple of values or a set.
        static auto write_wrapped(ostream & out, const string & text, std::size_t start, const string & indent) -> void
        {
            constexpr std::size_t width = 100;
            std::size_t column = start, line_start = 0, last_break = string::npos;
            // in a table's {...}, break only between its tuples, and never inside a set's
            bool in_table = false, in_set = false;
            int depth = 0;
            string result;
            for (std::size_t i = 0; i < text.size(); ++i) {
                char c = text[i];
                if ('{' == c) {
                    if (i >= 3 && 0 == text.compare(i - 3, 3, "in "))
                        in_table = true;
                    else
                        in_set = true;
                }
                else if ('}' == c)
                    in_table = in_set = false;
                else if ('(' == c && in_table)
                    ++depth;
                else if (')' == c && in_table)
                    --depth;
                else if (' ' == c && ! in_set && ! (in_table && depth > 0) && i + 1 < text.size() && ' ' != text[i + 1] && '=' != text[i + 1] && '[' != text[i + 1] && ! (i > 0 && '=' == text[i - 1]))
                    last_break = i;
                ++column;
                if (column > width && string::npos != last_break && last_break > line_start) {
                    result += text.substr(line_start, last_break - line_start) + "\n" + indent;
                    line_start = last_break + 1;
                    column = indent.size() + (i + 1 - line_start);
                    last_break = string::npos;
                }
            }
            result += text.substr(line_start);
            out << result << '\n';
        }

        // A definition's products, putting any names in them that are not yet queued on the
        // queue to be defined.
        auto products_of(const Definition & definition, deque<int> & queue, vector<bool> & queued) const -> vector<Product>
        {
            vector<Product> products;
            for (auto & table : definition.tables) {
                products.push_back(product_of(table));
                for (auto & n : products.back().names)
                    if (! queued[n]) {
                        queued[n] = true;
                        queue.push_back(n);
                    }
            }
            return products;
        }

        auto write_definition(ostream & out, int node, deque<int> & queue, vector<bool> & queued) const -> void
        {
            auto definition = define(node);
            auto & common = definition.common;
            auto products = products_of(definition, queue, queued);

            ostringstream head_stream;
            head_stream << name(node) << " [" << count(node) << "] = ";
            auto head = head_stream.str();
            if (1 == products.size()) {
                write_wrapped(out, head + (common.empty() ? "" : fixed_text(common) + " * ") + product_text(products.front()), 0, "    ");
                return;
            }

            // what every alternative assigns alike is written once, in front
            write_wrapped(out, head + (common.empty() ? "" : fixed_text(common) + " * ") + "one of", 0, "    ");
            for (auto & product : products)
                write_wrapped(out, "  | " + product_text(product), 0, "        ");
        }
    };

    // Text for LaTeX, with the characters that are special to it escaped.
    auto latex_escape(const string & s) -> string
    {
        string result;
        for (char c : s)
            switch (c) {
            case '\\': result += "\\textbackslash{}"; break;
            case '^': result += "\\textasciicircum{}"; break;
            case '~': result += "\\textasciitilde{}"; break;
            case '<': result += "\\textless{}"; break;
            case '>': result += "\\textgreater{}"; break;
            case '|': result += "\\textbar{}"; break;
            case '"': result += "\\char34{}"; break;
            case '{':
            case '}':
            case '$':
            case '&':
            case '#':
            case '%':
            case '_':
                result += '\\';
                result += c;
                break;
            default: result += c;
            }
        return result;
    }

    // A vertex name in maths: a single letter is a variable, and a number is a number, but
    // anything else would be set as a product of its letters, so it is text.
    auto latex_name(const string & s) -> string
    {
        auto is_digit = [](char c) { return c >= '0' && c <= '9'; };
        auto is_letter = [](char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); };
        if ((1 == s.size() && is_letter(s[0])) || (! s.empty() && std::all_of(s.begin(), s.end(), is_digit)))
            return s;
        return "\\textrm{" + latex_escape(s) + "}";
    }

    // Everything about how it looks is in these, and a document can define any of them first
    // to change it. TeX breaks the lines, so that it fits whatever width it is put in.
    const char * const latex_macros = R"(% how far in the names being defined, the factors, and what continues a line go
\providecommand{\CSheadwidth}{3em}
\providecommand{\CSfactorindent}{1.2em}
\providecommand{\CScontinueindent}{2em}
% a definition's name, what goes before its alternatives, and what marks each one
\providecommand{\CSname}[1]{S_{#1}}
\providecommand{\CSroot}{S}
\providecommand{\CSoneof}{\textrm{disjoint union of}}
\providecommand{\CSalternative}{\bullet}
% between factors, between assignments or members of a set, and between members of a tuple
\providecommand{\CStimes}{\times}
\providecommand{\CScomma}{,\allowbreak\,}
\providecommand{\CSspace}{\;}
\providecommand{\CSmapsto}{{\mapsto}}
\providecommand{\CSdistinctin}{\mathrel{\textrm{distinct in}}}
% one line: {its indent}{what goes in the indent}{its contents}{its count}
\providecommand{\CSline}[4]{{\par\noindent
    \dimen0=#1\relax \dimen2=\dimen0 \advance\dimen2 by \CScontinueindent\relax
    \hangindent=\dimen2 \hangafter=1 \rightskip=0pt plus 1fil \parfillskip=0pt
    \relpenalty=10000 \binoppenalty=10000
    \hbox to \dimen0{\hss$#2$\hskip0.3em}$#3$\hfill\hbox{$#4$}\par}}
\providecommand{\CSdefine}[3]{\CSline{\CSheadwidth}{#1 =}{#2}{#3}}
\providecommand{\CSor}[2]{\CSline{\CSheadwidth}{\CSalternative}{#1}{#2}}
\providecommand{\CSfactor}[1]{\CSline{\dimexpr\CSheadwidth+\CSfactorindent\relax}{\CStimes}{#1}{}}
)";

    struct LatexRenderer : Renderer
    {
        // names are numbered in the order they are first mentioned
        vector<int> number;
        int next_number = 1;

        explicit LatexRenderer(Renderer && r) :
            Renderer(std::move(r)),
            number(statement.nodes.size(), 0)
        {
        }

        auto latex_node(int node) -> string
        {
            if (node == statement.root)
                return "\\CSroot";
            if (0 == number[node])
                number[node] = next_number++;
            return "\\CSname{" + to_string(number[node]) + "}";
        }

        auto latex_fixed(const vector<pair<int, int>> & fixed) const -> string
        {
            string result;
            for (auto & [u, t] : fixed)
                result += (result.empty() ? "" : "\\CScomma ") + latex_name(names.variable(u)) + "\\CSmapsto " + latex_name(names.value(t));
            return result;
        }

        auto latex_factor(const Factor & factor) const -> string
        {
            auto variable = [&](int u) { return latex_name(names.variable(u)); };
            auto value = [&](int t) { return latex_name(names.value(t)); };
            if (Factor::Kind::Table != factor.kind)
                return "\\{" + join(factor.variables, variable, "\\CScomma ") + (Factor::Kind::Permutation == factor.kind ? "\\} = \\{" : "\\} \\CSdistinctin \\{") + join(factor.rows.front(), value, "\\CScomma ") + "\\}";

            auto tuple = [&](const vector<int> & items, auto && f) {
                return 1 == items.size() ? f(items.front()) : "(" + join(items, f, "\\CSspace ") + ")";
            };
            string text = tuple(factor.variables, variable) + " \\in \\{";
            for (unsigned r = 0; r < factor.rows.size(); ++r)
                text += (0 == r ? "" : "\\CScomma ") + tuple(factor.rows[r], value);
            return text + "\\}";
        }

        // A product's lines: its fixed values and its other factors have a line each, and its
        // names go at the end of the last of them.
        auto latex_lines(const vector<pair<int, int>> & common, const Product & product) -> vector<string>
        {
            vector<string> lines;
            auto fixed = common;
            fixed.insert(fixed.end(), product.fixed.begin(), product.fixed.end());
            std::sort(fixed.begin(), fixed.end());
            if (! fixed.empty())
                lines.push_back(latex_fixed(fixed));
            for (auto & f : product.blocks)
                lines.push_back(latex_factor(f));
            for (auto & f : product.distincts)
                lines.push_back(latex_factor(f));
            for (auto & n : product.names)
                if (lines.empty())
                    lines.push_back(latex_node(n));
                else
                    lines.back() += " \\allowbreak\\CStimes " + latex_node(n);
            if (lines.empty())
                lines.push_back("()");
            return lines;
        }

        auto write_latex_definition(ostream & out, int node, deque<int> & queue, vector<bool> & queued) -> void
        {
            auto definition = define(node);
            auto products = products_of(definition, queue, queued);
            auto factors = [&](const vector<string> & lines) {
                for (unsigned i = 1; i < lines.size(); ++i)
                    out << "\\CSfactor{" << lines[i] << "}\n";
            };

            out << "\\CSdefine{" << latex_node(node) << "}{";
            if (1 == products.size()) {
                auto lines = latex_lines(definition.common, products.front());
                out << lines.front() << "}{" << count(node) << "}\n";
                factors(lines);
                return;
            }

            // what every alternative assigns alike is written once, in front
            out << (definition.common.empty() ? "" : latex_fixed(definition.common) + " \\allowbreak\\CStimes ") << "\\CSoneof}{" << count(node) << "}\n";
            for (auto & product : products) {
                auto lines = latex_lines({}, product);
                out << "\\CSor{" << lines.front() << "}{" << product.objects << "}\n";
                factors(lines);
            }
        }
    };

    // Decides which nodes are named.
    auto make_renderer(const CountingStatement & statement, const CountingStatementNames & names) -> Renderer
    {
        auto & nodes = statement.nodes;
        auto n = nodes.size();

        // Only what the root reaches is rendered. Children have smaller ids than their parents.
        vector<bool> reached(n, false);
        vector<unsigned> parents(n, 0);
        reached.at(statement.root) = true;
        for (int i = statement.root; i >= 0; --i)
            if (reached[i])
                for (auto & c : nodes[i].children) {
                    reached[c] = true;
                    ++parents[c];
                }

        // A node with more than one object gets a name if it is shared, or if it is multiplied
        // by another child of an and with more than one object. A node with one object is a
        // single assignment, and a distinct node is a single set, and both are always written
        // out.
        Renderer renderer{statement, names, vector<bool>(n, false), vector<bool>(n, false)};
        loooong one{1};
        vector<bool> multiplied(n, false);
        for (unsigned i = 0; i < n; ++i) {
            if (! reached[i] || nodes[i].kind != CountingNodeKind::And)
                continue;
            unsigned many = 0;
            for (auto & c : nodes[i].children)
                if (one < nodes[c].count && nodes[c].kind != CountingNodeKind::Distinct)
                    ++many;
            if (many >= 2)
                for (auto & c : nodes[i].children)
                    if (one < nodes[c].count && nodes[c].kind != CountingNodeKind::Distinct)
                        renderer.named[c] = multiplied[c] = true;
        }
        for (unsigned i = 0; i < n; ++i)
            if (reached[i] && one < nodes[i].count && parents[i] >= 2 && nodes[i].kind != CountingNodeKind::Distinct)
                renderer.named[i] = true;
        renderer.named.at(statement.root) = true;

        // The alternatives of a table are written together, so a node can be shared between them
        // and still only be mentioned once. If it has a name only for being shared, and is
        // itself one table, it goes in place of the mention.
        vector<unsigned> mentions(n, 0);
        for (unsigned i = 0; i < n; ++i)
            if (renderer.named[i]) {
                auto tables = renderer.define(i).tables;
                renderer.in_place[i] = 1 == tables.size() && ! multiplied[i] && int(i) != statement.root;
                for (auto & table : tables)
                    for (auto & name : table.names)
                        ++mentions[name];
            }
        for (unsigned i = 0; i < n; ++i)
            if (mentions[i] >= 2)
                renderer.in_place[i] = false;

        return renderer;
    }

    // Writes the definitions of the root, and then of every name, in the order they are first
    // mentioned.
    auto write_definitions(const CountingStatement & statement, const std::function<void(int, deque<int> &, vector<bool> &)> & write) -> void
    {
        deque<int> queue{statement.root};
        vector<bool> queued(statement.nodes.size(), false);
        queued.at(statement.root) = true;
        while (! queue.empty()) {
            auto node = queue.front();
            queue.pop_front();
            write(node, queue, queued);
        }
    }
}

auto gss::render_counting_statement(ostream & out, const CountingStatement & statement, const CountingStatementNames & names) -> void
{
    auto renderer = make_renderer(statement, names);
    write_definitions(statement, [&](int node, deque<int> & queue, vector<bool> & queued) {
        renderer.write_definition(out, node, queue, queued);
    });
}

auto gss::render_counting_statement_latex(ostream & out, const CountingStatement & statement, const CountingStatementNames & names) -> void
{
    LatexRenderer renderer{make_renderer(statement, names)};
    out << "% Written by count_statement --latex. Needs no packages.\n"
        << "\\begingroup\n"
        << latex_macros;
    write_definitions(statement, [&](int node, deque<int> & queue, vector<bool> & queued) {
        renderer.write_latex_definition(out, node, queue, queued);
    });
    out << "\\endgroup\n";
}
