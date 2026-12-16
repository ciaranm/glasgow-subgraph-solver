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

        // One block of a table: "{u v} = {3 4}" if its rows are every way of putting its
        // variables at the same set of values, one each; "{u v} distinct in {3 4 5}" if they
        // are every way of putting them at distinct values of a set; and otherwise
        // "(u v) in {(3 4) (4 7)}".
        auto block_text(const Table & table, const vector<unsigned> & block) const -> string
        {
            auto rows = projection(table.rows, block);
            auto list = [&](const vector<int> & items, auto && f) {
                string s;
                for (auto & i : items)
                    s += (s.empty() ? "" : " ") + f(i);
                return s;
            };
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
                loooong ways{1};
                for (unsigned long i = 0; i < block.size(); ++i)
                    ways *= loooong{(unsigned long)(values.size() - i)};
                if (distinct && ways == loooong{(unsigned long)rows.size()}) {
                    vector<int> sorted_values(values.begin(), values.end());
                    return "{" + list(variables, names.variable) + (values.size() == block.size() ? "} = {" : "} distinct in {") + list(sorted_values, names.value) + "}";
                }
            }

            auto tuple = [&](const vector<int> & items, auto && f) {
                return 1 == items.size() ? list(items, f) : "(" + list(items, f) + ")";
            };
            std::sort(rows.begin(), rows.end());
            string text = tuple(variables, names.variable) + " in {";
            for (unsigned r = 0; r < rows.size(); ++r)
                text += (0 == r ? "" : " ") + tuple(rows[r], names.value);
            return text + "}";
        }

        // A distinct node: "u in {3 4 5}" for one variable, otherwise as a table block.
        auto distinct_text(int node) const -> string
        {
            auto & n = statement.nodes.at(node);
            auto list = [&](const vector<int> & items, auto && f) {
                string s;
                for (auto & i : items)
                    s += (s.empty() ? "" : " ") + f(i);
                return s;
            };
            if (1 == n.variables.size())
                return names.variable(n.variables.front()) + " in {" + list(n.values, names.value) + "}";
            return "{" + list(n.variables, names.variable) + (n.values.size() == n.variables.size() ? "} = {" : "} distinct in {") + list(n.values, names.value) + "}";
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

        // A table as a product: its fixed values, blocks for the rest and its distinct nodes,
        // each with its first variable, and its names, with how many objects it has.
        struct Product
        {
            vector<pair<int, int>> fixed;
            vector<pair<int, string>> blocks, distincts;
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
                product.blocks.emplace_back(table.variables[block.front()], block_text(table, block));

            product.objects *= loooong{(unsigned long)table.rows.size()};
            for (auto & d : table.distincts) {
                product.distincts.emplace_back(statement.nodes.at(d).variables.front(), distinct_text(d));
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
            std::sort(product.blocks.begin(), product.blocks.end());
            std::sort(product.distincts.begin(), product.distincts.end());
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
            for (auto & [_, text] : product.blocks)
                parts.push_back(text);
            for (auto & [_, text] : product.distincts)
                parts.push_back(text);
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

        auto write_definition(ostream & out, int node, deque<int> & queue, vector<bool> & queued) const -> void
        {
            auto definition = define(node);
            auto & common = definition.common;
            vector<Product> products;
            for (auto & table : definition.tables) {
                products.push_back(product_of(table));
                for (auto & n : products.back().names)
                    if (! queued[n]) {
                        queued[n] = true;
                        queue.push_back(n);
                    }
            }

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
}

auto gss::render_counting_statement(ostream & out, const CountingStatement & statement, const CountingStatementNames & names) -> void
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

    deque<int> queue{statement.root};
    vector<bool> queued(n, false);
    queued.at(statement.root) = true;
    while (! queue.empty()) {
        auto node = queue.front();
        queue.pop_front();
        renderer.write_definition(out, node, queue, queued);
    }
}
