#include <gss/counting_statement.hh>
#include <gss/innards/homomorphism_proofs.hh>
#include <gss/innards/proof.hh>
#include <gss/innards/split_proof.hh>

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <numeric>
#include <optional>
#include <ranges>
#include <set>
#include <stdexcept>
#include <streambuf>
#include <tuple>
#include <unordered_map>

using namespace gss;
using namespace gss::innards;

using std::make_unique;
using std::map;
using std::optional;
using std::pair;
using std::shared_ptr;
using std::string;
using std::to_string;
using std::tuple;
using std::unique_ptr;
using std::vector;

namespace
{
    auto g(int i) -> string
    {
        return "g" + to_string(i);
    }

    auto y(int u, int t) -> string
    {
        return counting_variable_name(u, t);
    }

    auto a(int i) -> string
    {
        return counting_activity_name(i);
    }

    auto t(int i, int j) -> string
    {
        return counting_tag_name(i, j);
    }

    // A node's gate says that its assignment set holds: all of a cube's literals, all of an
    // and's children, some child of an or. Its definition, as (the rows that say the gate
    // implies its definition, the row that says the definition implies the gate), and the
    // definition as one constraint, for the preserved set.
    struct GateDefinition
    {
        optional<string> forward;
        string backward, constraint;
    };

    // A distinct node's gate is the and of its sub-gates (see SplitProof::distinct), which
    // are given.
    auto gate_definition(int i, const CountingNode & node, const vector<string> & sub_gates) -> GateDefinition
    {
        vector<string> literals;
        if (node.kind == CountingNodeKind::Cube)
            for (auto & [u, v] : node.assignment)
                literals.push_back(y(u, v));
        else if (node.kind == CountingNodeKind::Distinct)
            literals = sub_gates;
        else
            for (auto & c : node.children)
                literals.push_back(g(c));

        auto k = to_string(literals.size());
        string forward, backward, constraint;
        if (node.kind == CountingNodeKind::Or) {
            forward = "1 ~" + g(i);
            backward = k + " " + g(i);
            for (auto & l : literals) {
                forward += " 1 " + l;
                backward += " 1 ~" + l;
                constraint += "1 " + l + " ";
            }
            return GateDefinition{forward + " >= 1", backward + " >= " + k, constraint + ">= 1"};
        }

        if (literals.empty())
            return GateDefinition{std::nullopt, "1 " + g(i) + " >= 1", ">= 0"};
        forward = k + " ~" + g(i);
        backward = "1 " + g(i);
        for (auto & l : literals) {
            forward += " 1 " + l;
            backward += " 1 ~" + l;
            constraint += "1 " + l + " ";
        }
        return GateDefinition{forward + " >= " + k, backward + " >= 1", constraint + ">= " + k};
    }

    auto ids(const vector<long> & lines) -> string
    {
        string result;
        for (auto & l : lines)
            result += " " + to_string(l);
        return result;
    }
}

namespace
{
    // The statement's text on its way to its file. It goes straight there, since there can be
    // a great deal of it, except while it is held, when its end can still be taken back.
    class StatementText : public std::streambuf
    {
    private:
        std::ostream & _file;
        bool _holding = false;

    public:
        string held;

        explicit StatementText(std::ostream & file) :
            _file(file)
        {
        }

        auto hold() -> void
        {
            _holding = true;
        }

        auto release() -> void
        {
            _file << held;
            held = string{};
            _holding = false;
        }

    protected:
        auto overflow(int_type c) -> int_type override
        {
            if (! traits_type::eq_int_type(c, traits_type::eof())) {
                auto as_char = traits_type::to_char_type(c);
                xsputn(&as_char, 1);
            }
            return traits_type::not_eof(c);
        }

        auto xsputn(const char * s, std::streamsize n) -> std::streamsize override
        {
            // if this fails, the file's stream remembers, and finish() looks
            if (_holding)
                held.append(s, n);
            else
                _file.write(s, n);
            return n;
        }
    };
}

struct SplitProof::Imp
{
    shared_ptr<Proof> proof;
    HomomorphismProofs * hom_proofs = nullptr;
    int pattern_size = 0, target_size = 0;
    optional<string> statement_file;
    bool keep_statement = false;
    std::ofstream statement_stream;
    bool finished = false;
    StatementText statement_text{statement_stream};
    std::ostream writer_stream{&statement_text};
    optional<CountingStatementWriter> writer;

    // While something tentative is under way, how to take back each thing done since, the
    // latest last, so that going backwards removes whatever uses a gate before the gate. A
    // line can also be forgotten in the meantime, so those that are still there are in
    // tentative_lines, and those being deleted are gathered up to go together.
    struct Tentative
    {
        std::size_t undo, text;
        int nodes;
    };
    vector<Tentative> tentative;
    vector<std::function<void()>> undo;
    std::set<long> tentative_lines;
    vector<long> lines_to_delete;

    auto on_take_back(std::function<void()> f) -> void
    {
        if (! tentative.empty())
            undo.push_back(std::move(f));
    }

    // a derived line at level 0
    auto note_line(long line) -> long
    {
        if (! tentative.empty()) {
            tentative_lines.insert(line);
            undo.push_back([this, line] {
                if (tentative_lines.erase(line))
                    lines_to_delete.push_back(line);
            });
        }
        return line;
    }

    auto delete_gathered_lines() -> void
    {
        if (! lines_to_delete.empty())
            proof->emit_proof_directive("del id" + ids(lines_to_delete) + " ;");
        lines_to_delete.clear();
    }

    // Take a gate's definition out of the core, when nothing else mentions it.
    auto delete_gate(const string & name, long forward, long backward) -> void
    {
        delete_gathered_lines();
        proof->emit_proof_directive("del id " + to_string(backward) + " : " + name + " -> 1 ;");
        if (forward)
            proof->emit_proof_directive("del id " + to_string(forward) + " : " + name + " -> 0 ;");
    }

    // the two halves of each copy y_p_t <-> x_p_t, and the at-most-one rows over y
    vector<vector<long>> y_implies_x, x_implies_y;
    vector<long> y_at_most_one;

    // With the premises' hints, u is at none of these values over x either, given that it is
    // at none of them over y, and so its at-least-one row is the contradiction.
    auto off_values_hints(const optional<vector<string>> & premises, int u, const vector<int> & values) const -> optional<vector<string>>
    {
        if (! premises)
            return std::nullopt;
        auto result = *premises;
        for (auto & t : values)
            result.push_back(to_string(x_implies_y[u][t]));
        result.push_back(proof->at_least_one_value_label(u));
        return result;
    }
    int number_of_assumptions = 0;

    // Each assumption's two rows: with it, none of its excluded assignments is made (0 if
    // it excludes none), and with none of them made, it holds.
    map<string, pair<long, long>> assumption_rows;

    // The statement so far, if it is to be kept, or for the end of the proof. Its nodes'
    // counts are only filled in at the end. For a proof, also each node's gate rows, and for
    // each or, the vertex that tells its children apart and their values there.
    CountingStatement statement;
    vector<long> forward, backward;
    map<int, pair<int, vector<int>>> separators;

    map<pair<vector<int>, vector<int>>, int> distincts;

    // The cubes, conjunctions and disjunctions written so far, by everything that goes into
    // them, so that one that comes up again is the node it was the first time. This is
    // emptied when it would go over its limit, which only costs some sharing. Inside
    // something tentative, what has been added since the outermost start is listed, in order
    // of node, to go with it.
    struct ContentsHash
    {
        auto operator()(const vector<int> & contents) const -> std::size_t
        {
            std::size_t result = contents.size();
            for (auto i : contents)
                result = (result * 1000003u) ^ std::size_t(i);
            return result;
        }
    };
    std::unordered_map<vector<int>, int, ContentsHash> written;
    vector<pair<int, const vector<int> *>> tentatively_written;
    unsigned long long written_bytes = 0, written_limit = 0, nodes_shared = 0;

    static auto approximate_bytes(const vector<int> & contents) -> unsigned long long
    {
        return 64 + contents.size() * sizeof(int);
    }

    template <typename Write_>
    auto shared_node(vector<int> contents, const Write_ & write) -> int
    {
        if (auto where = written.find(contents); where != written.end()) {
            ++nodes_shared;
            return where->second;
        }

        int node = write();
        auto bytes = approximate_bytes(contents);
        if (written_bytes + bytes > written_limit) {
            written.clear();
            tentatively_written.clear();
            written_bytes = 0;
        }
        written_bytes += bytes;
        auto where = written.emplace(move(contents), node).first;
        if (! tentative.empty())
            tentatively_written.emplace_back(node, &where->first);
        return node;
    }

    auto forget_written_from(int node) -> void
    {
        for (; ! tentatively_written.empty() && tentatively_written.back().first >= node; tentatively_written.pop_back()) {
            auto where = written.find(*tentatively_written.back().second);
            written_bytes -= approximate_bytes(where->first);
            written.erase(where);
        }
    }

    // The (node, pattern vertex, target vertex) triples that derive_footprints has derived,
    // with their lines.
    map<tuple<int, int, int>, long> footprint_lemmas;

    // A distinct node's gate is the and of sub-gates, each defined over y, and shared
    // between nodes: "u is at one of these values", and "at most one of these vertices is
    // at t". Each at-most-one sub-gate holds, by the input's injectivity, and those facts,
    // with the at-most-one rows over y they come from, are deleted before injectivity is.
    struct SubGate
    {
        string name, constraint;
        long forward = 0, backward = 0;
        // for an at-most-one sub-gate, the line saying that it holds
        long holds = 0;
    };
    vector<SubGate> sub_gates;
    map<pair<int, vector<int>>, int> in_set_gates;
    map<pair<vector<int>, int>, int> at_most_one_gates;
    map<pair<vector<int>, int>, long> y_at_most_one_over;
    vector<long> injectivity_lemmas;

    // For each distinct node, its sub-gates, by index: one per vertex, then, with two or
    // more vertices, one per value. The observer takes the next node's from pending.
    map<int, vector<int>> distinct_sub_gates;
    vector<int> pending_sub_gates;

    // For each pattern vertex, the values that some cube or distinct node below the root
    // gives it, so every value it has in a solution.
    auto used_values(int root) const -> vector<std::set<int>>
    {
        vector<std::set<int>> result(pattern_size);
        vector<char> seen(statement.nodes.size(), 0);
        vector<int> stack{root};
        seen[root] = 1;
        while (! stack.empty()) {
            auto & node = statement.nodes[stack.back()];
            stack.pop_back();
            for (auto & [u, t] : node.assignment)
                result[u].insert(t);
            for (auto & u : node.variables)
                if (u < pattern_size)
                    result[u].insert(node.values.begin(), node.values.end());
            for (auto & c : node.children)
                if (! seen[c]) {
                    seen[c] = 1;
                    stack.push_back(c);
                }
        }
        return result;
    }

    auto sub_gate_names(int node) const -> vector<string>
    {
        vector<string> result;
        if (auto d = distinct_sub_gates.find(node); d != distinct_sub_gates.end())
            for (auto & i : d->second)
                result.push_back(sub_gates[i].name);
        return result;
    }

    auto define_sub_gate(const string & name, const string & forward, const string & backward, const string & constraint) -> int
    {
        SubGate gate{name, constraint};
        proof->at_level_zero([&] {
            gate.forward = proof->emit_proof_line("red " + forward + " : " + name + " -> 0 ;");
            gate.backward = proof->emit_proof_line("red " + backward + " : " + name + " -> 1 ;");
            proof->emit_proof_directive("core id " + to_string(gate.forward) + " " + to_string(gate.backward) + " ;");
        });
        sub_gates.push_back(gate);
        on_take_back([this] {
            delete_gate(sub_gates.back().name, sub_gates.back().forward, sub_gates.back().backward);
            sub_gates.pop_back();
        });
        return sub_gates.size() - 1;
    }

    // u is at one of these values: an or over y
    auto in_set_gate(int u, const vector<int> & values) -> int
    {
        auto [where, inserted] = in_set_gates.emplace(pair{u, values}, -1);
        if (inserted) {
            auto name = "ds" + to_string(sub_gates.size());
            auto d = to_string(values.size());
            string forward = "1 ~" + name, backward = d + " " + name, constraint;
            for (auto & t : values) {
                forward += " 1 " + y(u, t);
                backward += " 1 ~" + y(u, t);
                constraint += "1 " + y(u, t) + " ";
            }
            where->second = define_sub_gate(name, forward + " >= 1", backward + " >= " + d, constraint + ">= 1");
            on_take_back([this, key = where->first] { in_set_gates.erase(key); });
        }
        return where->second;
    }

    // At most one of these vertices is at t, over y, from the input's injectivity row on t
    // and the copies y -> x, weakening away the other vertices.
    auto y_at_most_one_of(const vector<int> & vertices, int t) -> long
    {
        auto [where, inserted] = y_at_most_one_over.emplace(pair{vertices, t}, 0);
        if (inserted) {
            string line = "pol " + proof->injectivity_labels().at(t);
            for (auto & u : vertices)
                line += " " + to_string(y_implies_x[u][t]) + " +";
            for (int v = 0; v < pattern_size; ++v)
                if (! std::ranges::binary_search(vertices, v))
                    line += " x" + proof->variable_name(v, t) + " w";
            proof->at_level_zero([&] { where->second = proof->emit_proof_line(line + " ;"); });
            injectivity_lemmas.push_back(note_line(where->second));
            on_take_back([this, key = where->first] {
                injectivity_lemmas.pop_back();
                y_at_most_one_over.erase(key);
            });
        }
        return where->second;
    }

    // At most one of these vertices is at t: a reified cardinality constraint, which holds.
    auto at_most_one_gate(const vector<int> & vertices, int t) -> int
    {
        auto [where, inserted] = at_most_one_gates.emplace(pair{vertices, t}, -1);
        if (inserted) {
            auto name = "ds" + to_string(sub_gates.size());
            auto k = to_string(vertices.size() - 1);
            string forward = k + " ~" + name, backward = "2 " + name, constraint;
            for (auto & u : vertices) {
                forward += " 1 ~" + y(u, t);
                backward += " 1 " + y(u, t);
                constraint += "1 ~" + y(u, t) + " ";
            }
            where->second = define_sub_gate(name, forward + " >= " + k, backward + " >= 2", constraint + ">= " + k);
            auto amo = y_at_most_one_of(vertices, t);
            proof->at_level_zero([&] {
                injectivity_lemmas.push_back(note_line(proof->emit_proof_line(
                    "pol " + to_string(sub_gates[where->second].backward) + " " + to_string(amo) + " + s ;")));
            });
            sub_gates[where->second].holds = injectivity_lemmas.back();
            on_take_back([this, key = where->first] {
                injectivity_lemmas.pop_back();
                at_most_one_gates.erase(key);
            });
        }
        return where->second;
    }
};

SplitProof::SplitProof(const shared_ptr<Proof> & proof, HomomorphismProofs * hom_proofs, int pattern_size, int target_size,
    const optional<string> & statement_file, bool keep_statement, unsigned long long sharing_limit) :
    _imp(make_unique<Imp>())
{
    _imp->written_limit = sharing_limit;
    _imp->proof = proof;
    _imp->hom_proofs = hom_proofs;
    _imp->pattern_size = pattern_size;
    _imp->target_size = target_size;
    _imp->statement_file = statement_file;
    _imp->keep_statement = keep_statement;
    if (statement_file) {
        _imp->statement_stream.open(*statement_file);
        if (! _imp->statement_stream)
            throw ProofError{"Error writing counting statement to '" + *statement_file + "'"};
    }
    else
        // with nowhere to put it, a stream does not turn anything into text
        _imp->writer_stream.rdbuf(nullptr);
}

SplitProof::~SplitProof()
{
    // an incomplete statement, or none at all because there were no solutions, is not left
    // lying around to be mistaken for a real one
    if (_imp->statement_file && ! _imp->finished) {
        _imp->statement_stream.close();
        std::remove(_imp->statement_file->c_str());
    }
}

auto SplitProof::add_stats(std::list<string> & stats) const -> void
{
    stats.push_back("statement_nodes = " + to_string(_imp->writer->number_of_nodes()));
    stats.push_back("statement_nodes_shared = " + to_string(_imp->nodes_shared));
}

auto SplitProof::proving() const -> bool
{
    return bool(_imp->proof);
}

auto SplitProof::begin(const vector<int> & free_choices) -> void
{
    _imp->statement.domain_sizes.assign(_imp->pattern_size, _imp->target_size);
    _imp->statement.domain_sizes.insert(_imp->statement.domain_sizes.end(), free_choices.begin(), free_choices.end());
    _imp->writer.emplace(_imp->writer_stream, _imp->statement.domain_sizes);
    // Without a proof, the statement is only written or kept, as a compressed form of the
    // solutions.
    if (! _imp->proof) {
        if (_imp->keep_statement)
            _imp->writer->set_observer([this](int, const CountingNode & node) {
                _imp->statement.nodes.push_back(CountingNode{node.kind, 0, node.assignment, node.children, node.variables, node.values});
            });
        return;
    }
    // Each node's gate is defined, both ways, into the core, while it is still fresh: VeriPB
    // checks a definition against the derived constraints too, so the rows that say what a
    // gate implies cannot wait until the search has derived things about it.
    _imp->writer->set_observer([this](int i, const CountingNode & node) {
        auto & proof = *_imp->proof;
        if (node.kind == CountingNodeKind::Distinct) {
            _imp->distinct_sub_gates.emplace(i, std::move(_imp->pending_sub_gates));
            _imp->pending_sub_gates.clear();
        }
        auto definition = gate_definition(i, node, _imp->sub_gate_names(i));
        proof.at_level_zero([&] {
            long forward = 0;
            if (definition.forward)
                forward = proof.emit_proof_line("red " + *definition.forward + " : " + g(i) + " -> 0 ;");
            auto backward = proof.emit_proof_line("red " + definition.backward + " : " + g(i) + " -> 1 ;");
            proof.emit_proof_directive("core id" + (forward ? " " + to_string(forward) : string{}) + " " + to_string(backward) + " ;");
            _imp->forward.push_back(forward);
            _imp->backward.push_back(backward);
        });
        _imp->statement.nodes.push_back(CountingNode{node.kind, 0, node.assignment, node.children, node.variables, node.values});
        _imp->on_take_back([imp = _imp.get(), i] {
            imp->delete_gate(g(i), imp->forward.back(), imp->backward.back());
            imp->forward.pop_back();
            imp->backward.pop_back();
            imp->statement.nodes.pop_back();
            imp->distinct_sub_gates.erase(i);
            imp->separators.erase(i);
        });
    });

    auto & proof = *_imp->proof;

    // Each y_p_t is a copy of x_p_t, and joins the preserved set. (The x side leaves it in
    // finish, once nothing but the copies mentions x.)
    proof.emit_proof_directive("% the statement's variables are copies of the encoding's");
    _imp->y_implies_x.resize(_imp->pattern_size);
    _imp->x_implies_y.resize(_imp->pattern_size);
    for (int p = 0; p < _imp->pattern_size; ++p)
        for (int v = 0; v < _imp->target_size; ++v) {
            auto x = "x" + proof.variable_name(p, v);
            auto forward = proof.emit_proof_line("red 1 ~" + y(p, v) + " 1 " + x + " >= 1 : " + y(p, v) + " -> 0 ;");
            auto backward = proof.emit_proof_line("red 1 " + y(p, v) + " 1 ~" + x + " >= 1 : " + y(p, v) + " -> 1 ;");
            proof.emit_proof_directive("core id " + to_string(forward) + " " + to_string(backward) + " ;");
            proof.emit_proof_directive("preserved_add " + y(p, v) + " : 1 " + x + " >= 1 ;");
            _imp->y_implies_x[p].push_back(forward);
            _imp->x_implies_y[p].push_back(backward);
        }

    // The exactly-one rows over y, which the tagged formula has: at least one by unit
    // propagation through the copies, and at most one by adding the y -> x halves of the
    // copies to the encoding's at most one over x.
    for (int p = 0; p < _imp->pattern_size; ++p) {
        string at_least = "rup", at_most = "pol " + proof.at_most_one_value_label(p);
        for (int v = 0; v < _imp->target_size; ++v) {
            at_least += " 1 " + y(p, v);
            at_most += " " + to_string(_imp->y_implies_x[p][v]) + " +";
        }
        auto al = proof.emit_proof_line(at_least + " >= 1 ;");
        auto am = proof.emit_proof_line(at_most + " ;");
        _imp->y_at_most_one.push_back(am);
        proof.emit_proof_directive("core id " + to_string(al) + " " + to_string(am) + " ;");
    }
}

auto SplitProof::cube(vector<pair<int, int>> assignment) -> int
{
    // in a canonical order, so that the same cube shares one node (and a repeated pair is
    // one literal)
    std::sort(assignment.begin(), assignment.end());
    assignment.erase(std::unique(assignment.begin(), assignment.end()), assignment.end());
    vector<int> contents{int(CountingNodeKind::Cube)};
    for (auto & [u, v] : assignment) {
        contents.push_back(u);
        contents.push_back(v);
    }
    return _imp->shared_node(move(contents), [&] { return _imp->writer->add_cube(assignment); });
}

auto SplitProof::conjunction(vector<int> children) -> int
{
    if (1 == children.size())
        return children[0];
    std::sort(children.begin(), children.end());
    vector<int> contents{int(CountingNodeKind::And)};
    contents.insert(contents.end(), children.begin(), children.end());
    return _imp->shared_node(move(contents), [&] { return _imp->writer->add_and(children); });
}

auto SplitProof::disjunction(const vector<int> & children, int vertex, const vector<int> & values) -> int
{
    if (1 == children.size())
        return children[0];

    // the statement lists children in increasing order, and the tags follow that order
    vector<unsigned> order(children.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](unsigned i, unsigned j) { return children[i] < children[j]; });
    vector<int> sorted_children, sorted_values;
    for (auto & i : order) {
        sorted_children.push_back(children[i]);
        sorted_values.push_back(values.at(i));
    }

    // What tells the children apart is a fact about the children, so if these have been told
    // apart by another vertex before, that still does.
    vector<int> contents{int(CountingNodeKind::Or)};
    contents.insert(contents.end(), sorted_children.begin(), sorted_children.end());
    return _imp->shared_node(move(contents), [&] {
        auto id = _imp->writer->add_or(sorted_children);
        if (_imp->proof)
            _imp->separators.emplace(id, pair{vertex, move(sorted_values)});
        return id;
    });
}

auto SplitProof::distinct(const vector<int> & vertices, const vector<int> & values) -> int
{
    auto [where, inserted] = _imp->distincts.emplace(pair{vertices, values}, -1);
    if (inserted) {
        if (_imp->proof) {
            _imp->pending_sub_gates.clear();
            for (auto & u : vertices)
                _imp->pending_sub_gates.push_back(_imp->in_set_gate(u, values));
            if (vertices.size() >= 2)
                for (auto & t : values)
                    _imp->pending_sub_gates.push_back(_imp->at_most_one_gate(vertices, t));
        }
        where->second = _imp->writer->add_distinct(vertices, values);
        _imp->on_take_back([imp = _imp.get(), key = where->first] { imp->distincts.erase(key); });
    }
    return where->second;
}

auto SplitProof::distinct_lemmas(const vector<string> & premises, const vector<int> & vertices, const vector<int> & values,
    const Hints & hints) -> vector<long>
{
    vector<long> result;
    if (! _imp->proof)
        return result;
    for (auto & u : vertices) {
        auto h = _imp->in_set_gates.at(pair{u, values});
        auto literals = premises;
        literals.push_back(_imp->sub_gates[h].name);
        // without the sub-gate, u is at none of the values over y
        auto these = _imp->off_values_hints(hints, u, values);
        if (these)
            these->push_back(to_string(_imp->sub_gates[h].backward));
        result.push_back(rup(literals, true, these));
    }
    return result;
}

auto SplitProof::distinct_impossible(const vector<string> & premises, const vector<int> & vertices, const vector<int> & values,
    const Hints & hints) -> vector<long>
{
    vector<long> result;
    if (! _imp->proof)
        return result;
    // each vertex is at one of the values, and each value has at most one of them, so
    // adding everything up, k vertices fit into fewer than k values, which they cannot
    for (auto & u : vertices) {
        auto literals = premises;
        for (auto & t : values)
            literals.push_back(y(u, t));
        result.push_back(rup(literals, true, _imp->off_values_hints(hints, u, values)));
    }
    if (! values.empty()) {
        string line = "pol";
        for (unsigned i = 0; i < result.size(); ++i)
            line += " " + to_string(result[i]) + (0 == i ? "" : " +");
        for (auto & t : values)
            line += " " + to_string(_imp->y_at_most_one_of(vertices, t)) + " +";
        line += " " + to_string(vertices.size()) + " d ;";
        _imp->proof->at_level_zero([&] { result.push_back(_imp->note_line(_imp->proof->emit_proof_line(line))); });
    }
    return result;
}

auto SplitProof::gate(int node) const -> string
{
    return g(node);
}

auto SplitProof::statement_variable(int v, int t) const -> string
{
    return y(v, t);
}

auto SplitProof::assumption_hints(const string & name) const -> Hints
{
    auto where = _imp->assumption_rows.find(name);
    if (where == _imp->assumption_rows.end())
        return std::nullopt;
    vector<string> result;
    if (where->second.first)
        result.push_back(to_string(where->second.first));
    return result;
}

auto SplitProof::follows_assumption_hints(const string & name, const string & other) const -> Hints
{
    auto mine = assumption_hints(name);
    auto theirs = _imp->assumption_rows.find(other);
    if (! mine || theirs == _imp->assumption_rows.end())
        return std::nullopt;
    if (other != name)
        mine->push_back(to_string(theirs->second.second));
    return mine;
}

auto SplitProof::footprint_hints(int node, const vector<unsigned> & vertices, std::span<const int> key) const -> Hints
{
    vector<string> result;
    if (-1 == node)
        return result;
    for (unsigned i = 0; i < key.size(); ++i)
        if (-1 != key[i]) {
            auto where = _imp->footprint_lemmas.find(tuple{node, int(vertices[i]), key[i]});
            if (where == _imp->footprint_lemmas.end() || ! where->second)
                return std::nullopt;
            result.push_back(to_string(where->second));
            result.push_back(to_string(_imp->y_implies_x[vertices[i]][key[i]]));
            result.push_back(_imp->proof->injectivity_label(key[i]));
        }
    return result;
}

auto SplitProof::clash_hints(int a, int v, int b, int w, int t) const -> Hints
{
    auto one = _imp->footprint_lemmas.find(tuple{a, v, t}), other = _imp->footprint_lemmas.find(tuple{b, w, t});
    if (one == _imp->footprint_lemmas.end() || other == _imp->footprint_lemmas.end() || ! one->second || ! other->second)
        return std::nullopt;
    return vector<string>{to_string(one->second), to_string(_imp->y_implies_x[v][t]), _imp->proof->injectivity_label(t),
        to_string(other->second), to_string(_imp->y_implies_x[w][t])};
}

auto SplitProof::gate_from_children(int node) const -> long
{
    return _imp->backward.at(node);
}

auto SplitProof::distinct_hints(const vector<int> & vertices, const vector<int> & values) const -> Hints
{
    auto where = _imp->distincts.find(pair{vertices, values});
    if (where == _imp->distincts.end())
        return std::nullopt;
    vector<string> result{to_string(_imp->backward.at(where->second))};
    for (auto & i : _imp->distinct_sub_gates.at(where->second))
        if (_imp->sub_gates[i].holds)
            result.push_back(to_string(_imp->sub_gates[i].holds));
    return result;
}

auto SplitProof::assumption(const vector<pair<int, int>> & excluded) -> string
{
    auto name = "sa" + to_string(++_imp->number_of_assumptions);
    if (! _imp->proof)
        return name;
    auto & proof = *_imp->proof;
    auto k = to_string(excluded.size());
    string all = "red " + k + " ~" + name, not_all = "red 1 " + name;
    for (auto & [v, t] : excluded) {
        all += " 1 ~x" + proof.variable_name(v, t);
        not_all += " 1 x" + proof.variable_name(v, t);
    }
    long all_line = 0, not_all_line = 0;
    proof.at_level_zero([&] {
        if (! excluded.empty())
            all_line = _imp->note_line(proof.emit_proof_line(all + " >= " + k + " : " + name + " -> 0 ;"));
        not_all_line = _imp->note_line(proof.emit_proof_line(not_all + " >= 1 : " + name + " -> 1 ;"));
    });
    _imp->assumption_rows.emplace(name, pair{all_line, not_all_line});
    _imp->on_take_back([imp = _imp.get(), name] { imp->assumption_rows.erase(name); });
    return name;
}

auto SplitProof::rup(const vector<string> & literals, bool at_level_zero, const Hints & hints) -> long
{
    if (! _imp->proof)
        return 0;
    string line = "rup";
    for (auto & l : literals)
        line += " 1 " + l;
    line += " >= 1";
    if (hints) {
        line += " :";
        for (auto & h : *hints)
            line += " " + h;
    }
    line += " ;";
    long result = 0;
    if (at_level_zero)
        _imp->proof->at_level_zero([&] { result = _imp->note_line(_imp->proof->emit_proof_line(line)); });
    else
        result = _imp->proof->emit_proof_line(line);
    return result;
}

auto SplitProof::derive_footprints(const vector<std::tuple<int, int, int>> & lemmas) -> void
{
    // Each follows by unit propagation through the gates' definitions: every cube below the
    // node, by every path, puts the vertex at the value, or lies below a node with a lemma
    // that says so.
    if (! _imp->proof)
        return;
    auto & proof = *_imp->proof;
    proof.at_level_zero([&] {
        for (auto & lemma : lemmas) {
            // a shared node may have been here before
            auto [where, inserted] = _imp->footprint_lemmas.emplace(lemma, 0);
            if (! inserted)
                continue;
            auto & [node, v, t] = lemma;
            where->second = _imp->note_line(proof.emit_proof_line("rup 1 ~" + gate(node) + " 1 " + statement_variable(v, t) + " >= 1 ;"));
            _imp->on_take_back([imp = _imp.get(), lemma] { imp->footprint_lemmas.erase(lemma); });
        }
    });
}

auto SplitProof::forget(const vector<long> & lines) -> void
{
    if (lines.empty() || ! _imp->proof)
        return;
    _imp->proof->at_level_zero([&] { _imp->proof->emit_proof_directive("del id" + ids(lines) + " ;"); });
    if (! _imp->tentative.empty())
        for (auto & line : lines)
            _imp->tentative_lines.erase(line);
}

auto SplitProof::start_tentative() -> void
{
    _imp->statement_text.hold();
    _imp->tentative.push_back(Imp::Tentative{_imp->undo.size(), _imp->statement_text.held.size(), _imp->writer->number_of_nodes()});
}

auto SplitProof::keep_tentative() -> void
{
    _imp->tentative.pop_back();
    if (_imp->tentative.empty()) {
        _imp->undo.clear();
        _imp->tentative_lines.clear();
        _imp->tentatively_written.clear();
        _imp->statement_text.release();
    }
}

auto SplitProof::take_back_tentative() -> void
{
    auto start = _imp->tentative.back();
    auto go_back = [&] {
        while (_imp->undo.size() > start.undo) {
            _imp->undo.back()();
            _imp->undo.pop_back();
        }
        _imp->delete_gathered_lines();
    };
    if (_imp->proof)
        _imp->proof->at_level_zero(go_back);
    else
        go_back();
    _imp->forget_written_from(start.nodes);
    _imp->writer->take_back_from(start.nodes);
    if (_imp->keep_statement && ! _imp->proof)
        _imp->statement.nodes.erase(_imp->statement.nodes.begin() + start.nodes, _imp->statement.nodes.end());
    _imp->statement_text.held.resize(start.text);
    _imp->tentative.pop_back();
    if (_imp->tentative.empty())
        _imp->statement_text.release();
}

namespace
{
    // Lemmas "node m's gate implies a fact about vertex v", each by one hinted RUP, built
    // per node bottom up: from a cube's forward row, from one child's lemma for an and, or
    // from every child's lemma for an or. A fact is y_v_w ("is") or ~y_v_w ("not").
    class VertexLemmas
    {
    public:
        enum class Fact
        {
            Is,
            Not
        };

        // the fact, the vertex, and the value
        using Key = tuple<Fact, int, int>;

    private:
        Proof & _proof;
        const CountingStatement & _statement;
        const vector<long> & _forward;
        const vector<long> & _y_at_most_one;

        // how each (node, fact) is refuted: -1 a cube, -2 an or, -3 not at all, or the child
        // an and uses
        map<pair<int, Key>, int> _how;
        map<pair<int, Key>, long> _lemmas;

    public:
        vector<pair<long, vector<long>>> lemmas_and_hints;

        VertexLemmas(Proof & proof, const CountingStatement & statement, const vector<long> & forward,
            const vector<long> & y_at_most_one) :
            _proof(proof),
            _statement(statement),
            _forward(forward),
            _y_at_most_one(y_at_most_one)
        {
        }

        auto supports(const Key & key, int value) const -> bool
        {
            auto & [fact, _, w] = key;
            switch (fact) {
            case Fact::Is: return value == w;
            case Fact::Not: return value != w;
            }
            return false;
        }

        auto row(int node, const Key & key) const -> string
        {
            auto & [fact, v, w] = key;
            string result = "1 ~" + g(node);
            switch (fact) {
            case Fact::Is: result += " 1 " + y(v, w); break;
            case Fact::Not: result += " 1 ~" + y(v, w); break;
            }
            return result + " >= 1";
        }

        auto plan(int n, const Key & key) -> void
        {
            auto v = std::get<1>(key);
            vector<pair<int, bool>> stack{{n, false}};
            while (! stack.empty()) {
                auto [m, expanded] = stack.back();
                stack.pop_back();
                if (_how.contains({m, key}))
                    continue;
                auto & node = _statement.nodes[m];
                if (node.kind == CountingNodeKind::Distinct) {
                    // never needed: an or's children are told apart by vertices outside
                    // any distinct node below them
                    _how.emplace(pair{m, key}, -3);
                    continue;
                }
                if (node.kind == CountingNodeKind::Cube) {
                    bool ok = std::ranges::any_of(node.assignment, [&](const auto & uv) { return uv.first == v && supports(key, uv.second); });
                    _how.emplace(pair{m, key}, ok ? -1 : -3);
                    continue;
                }
                if (! expanded) {
                    stack.emplace_back(m, true);
                    for (auto & c : node.children)
                        if (! _how.contains({c, key}))
                            stack.emplace_back(c, false);
                    continue;
                }
                if (node.kind == CountingNodeKind::And) {
                    // any child that refutes it will do, but a cube is quickest
                    int chosen = -3;
                    for (auto & c : node.children)
                        if (_how.at({c, key}) != -3 && (chosen == -3 || _statement.nodes[c].kind == CountingNodeKind::Cube))
                            chosen = c;
                    _how.emplace(pair{m, key}, chosen);
                }
                else
                    _how.emplace(pair{m, key}, std::ranges::all_of(node.children, [&](int c) { return _how.at({c, key}) != -3; }) ? -2 : -3);
            }
        }

        // The lemma for node n, deriving it and those below it as needed, into the core.
        auto get(int n, const Key & key) -> long
        {
            if (auto l = _lemmas.find({n, key}); l != _lemmas.end())
                return l->second;

            plan(n, key);
            vector<long> fresh;
            if (-3 == _how.at({n, key})) {
                // it does not hold, so there is no proof of it: leave VeriPB to say so
                auto line = _proof.emit_proof_line("rup " + row(n, key) + " ;");
                _lemmas.emplace(pair{n, key}, line);
                lemmas_and_hints.emplace_back(line, vector<long>{});
                fresh.push_back(line);
            }
            else {
                vector<pair<int, bool>> stack{{n, false}};
                while (! stack.empty()) {
                    auto [m, expanded] = stack.back();
                    stack.pop_back();
                    if (_lemmas.contains({m, key}))
                        continue;
                    auto how = _how.at({m, key});
                    vector<int> below;
                    if (-2 == how)
                        below = _statement.nodes[m].children;
                    else if (how >= 0)
                        below = {how};
                    if (! expanded) {
                        stack.emplace_back(m, true);
                        for (auto & c : below)
                            if (! _lemmas.contains({c, key}))
                                stack.emplace_back(c, false);
                        continue;
                    }
                    vector<long> hints{_forward[m]};
                    for (auto & c : below)
                        hints.push_back(_lemmas.at({c, key}));
                    if (-1 == how && std::get<0>(key) == Fact::Not)
                        hints.push_back(_y_at_most_one[std::get<1>(key)]);
                    auto line = _proof.emit_proof_line("rup " + row(m, key) + " : ~" + ids(hints) + " ;");
                    _lemmas.emplace(pair{m, key}, line);
                    lemmas_and_hints.emplace_back(line, move(hints));
                    fresh.push_back(line);
                }
            }
            _proof.emit_proof_directive("core id" + ids(fresh) + " ;");
            return _lemmas.at({n, key});
        }
    };
}

namespace
{
    // Finds, for a row of the input, the gates' rows that show it follows from the root: given
    // that p is at t, and that q is somewhere the row does not allow, every way of satisfying
    // the statement is ruled out. Checking a row by propagating from the root visits the whole
    // statement every time, and there are many rows. Instead, for an or with many children,
    // and some p and t, one lemma says which few of its children put p at t, and after that
    // each row only has to look at those. Each lemma is derived when a row first reaches its
    // or for that p and t: deriving them all, for every or and every value, can be far more
    // than the rows ever use (over 10^8 lemmas, on a statement of 3 * 10^7 nodes).
    class RowRefuter
    {
    public:
        // an or is worth a lemma if it rules out at least this many children
        static constexpr int worth_a_lemma = 4;
        // with more hints than this, it is as well to let VeriPB propagate
        static constexpr unsigned too_many_hints = 1000;

    private:
        Proof & _proof;
        const CountingStatement & _statement;
        const vector<long> & _forward;
        const vector<long> & _y_at_most_one;
        const vector<vector<long>> & _y_implies_x;
        const vector<vector<long>> & _x_implies_y;
        // for a distinct node and a position among its sub-gates, the sub-gate's forward row
        const std::function<auto(int, int)->long> _sub_gate_forward;
        int _root;
        long _root_line;

        // For the pattern vertex last analysed (see analyse): whether each node is below the
        // root, and whether it says anything about the vertex, which values it can give it,
        // and for an and or a distinct, which child or position says it.
        int _analysed = -1;
        vector<char> _live, _says;
        vector<vector<int>> _values;
        vector<int> _teller;

        // For that vertex, by or and value: the lemma, or 0 if too few children are ruled out
        // for one to be worth it, and the children that it leaves.
        struct Survivors
        {
            long line;
            vector<int> children;
        };
        map<pair<int, int>, Survivors> _survivors;

        // For that vertex, by node: the lemma that its gate puts the vertex at one of the
        // values it can give it.
        map<int, long> _at_one_of;

        // lemmas derived during the current hints_for, to go into the core when it is done
        vector<long> _fresh;

        // the row being refuted: p is at t, and q is either at t too, or at none of permitted
        int _p = 0, _t = 0, _q = 0;
        const vector<char> * _permitted = nullptr;

        // For each node, whether it is refuted, which child or vertex does it, and whether its
        // hints are out yet: valid if the stamp is the current one.
        enum class How : char
        {
            No,
            ByP,
            ByQ,
            ByBoth,
            ByChild,
            ByChildren
        };
        vector<unsigned> _stamp, _emitted;
        vector<How> _how;
        vector<int> _which;
        unsigned _now = 0;
        unsigned _visited = 0;
        bool _need_p_at_most_one = false;
        vector<long> _hints;

        auto value_in_cube(const CountingNode & node, int v) const -> int
        {
            for (auto & [u, t] : node.assignment)
                if (u == v)
                    return t;
            return -1;
        }

        auto q_ruled_out_at(int value) const -> bool
        {
            return _permitted ? (*_permitted)[value] : value != _t;
        }

        auto derive(const string & row, vector<long> hints) -> long
        {
            auto line = _proof.emit_proof_line("rup " + row + " >= 1 : ~" + ids(hints) + " ;");
            lemmas_and_hints.emplace_back(line, move(hints));
            _fresh.push_back(line);
            return line;
        }

        // A child's gate implies that p is at one of the values it can give it.
        auto at_one_of_row(int c) -> long
        {
            auto & nodes = _statement.nodes;
            if (nodes[c].kind == CountingNodeKind::Cube)
                return _forward[c];
            auto [where, inserted] = _at_one_of.emplace(c, 0);
            if (inserted) {
                vector<long> hints;
                std::set<int> seen;
                std::function<auto(int)->void> collect = [&](int n) {
                    if (! seen.insert(n).second)
                        return;
                    switch (nodes[n].kind) {
                    case CountingNodeKind::Cube: break;
                    case CountingNodeKind::Distinct: hints.push_back(_sub_gate_forward(n, _teller[n])); break;
                    case CountingNodeKind::And: collect(_teller[n]); break;
                    case CountingNodeKind::Or:
                        for (auto & d : nodes[n].children)
                            collect(d);
                        break;
                    }
                    hints.push_back(_forward[n]);
                };
                collect(c);
                string row = "1 ~" + g(c);
                for (auto & u : _values[c])
                    row += " 1 " + y(_analysed, u);
                where->second = derive(row, move(hints));
            }
            return where->second;
        }

        // The children of or n that might put p at t, deriving the lemma that says so the
        // first time it is asked for, if it is worth one.
        auto children_to_refute(int n) -> const vector<int> &
        {
            auto & children = _statement.nodes[n].children;
            if (std::ssize(children) < worth_a_lemma || ! _says[n] || ! std::ranges::binary_search(_values[n], _t))
                return children;
            auto [where, inserted] = _survivors.try_emplace(pair{n, _t}, Survivors{0, {}});
            if (inserted) {
                vector<int> survive, out;
                for (auto & c : children)
                    (std::ranges::binary_search(_values[c], _t) ? survive : out).push_back(c);
                if (std::ssize(out) >= worth_a_lemma) {
                    vector<long> hints{_y_at_most_one[_p]};
                    for (auto & c : out)
                        hints.push_back(at_one_of_row(c));
                    hints.push_back(_forward[n]);
                    string row = "1 ~" + g(n) + " 1 ~" + y(_p, _t);
                    for (auto & c : survive)
                        row += " 1 " + g(c);
                    where->second = Survivors{derive(row, move(hints)), move(survive)};
                }
            }
            return where->second.line ? where->second.children : children;
        }

        auto refuted(int n) -> bool
        {
            if (_stamp[n] == _now)
                return _how[n] != How::No;
            if (++_visited > 4 * too_many_hints)
                return false;
            auto & node = _statement.nodes[n];
            auto how = How::No;
            int which = -1;
            switch (node.kind) {
            case CountingNodeKind::Cube:
                if (auto at = value_in_cube(node, _p); at != -1 && at != _t)
                    how = How::ByP;
                else if (auto at = value_in_cube(node, _q); at != -1 && q_ruled_out_at(at)) {
                    how = How::ByQ;
                    which = at;
                }
                break;
            case CountingNodeKind::Distinct: {
                auto position = [&](int v) -> int {
                    auto where = std::ranges::find(node.variables, v);
                    return where == node.variables.end() ? -1 : where - node.variables.begin();
                };
                auto p_at = position(_p), q_at = position(_q);
                auto t_at = std::ranges::find(node.values, _t);
                if (p_at != -1 && t_at == node.values.end()) {
                    how = How::ByP;
                    which = p_at;
                }
                else if (q_at != -1 && std::ranges::all_of(node.values, [&](int u) { return q_ruled_out_at(u); })) {
                    how = How::ByQ;
                    which = q_at;
                }
                else if (p_at != -1 && q_at != -1 && ! _permitted) {
                    how = How::ByBoth;
                    which = node.variables.size() + (t_at - node.values.begin());
                }
            } break;
            case CountingNodeKind::And:
                for (bool cubes : {true, false})
                    for (auto & c : node.children)
                        if (how == How::No && cubes == (_statement.nodes[c].kind == CountingNodeKind::Cube) && refuted(c)) {
                            how = How::ByChild;
                            which = c;
                        }
                break;
            case CountingNodeKind::Or:
                if (std::ranges::all_of(children_to_refute(n), [&](int c) { return refuted(c); }))
                    how = How::ByChildren;
                break;
            }
            _stamp[n] = _now;
            _how[n] = how;
            _which[n] = which;
            return how != How::No;
        }

        auto hint(int n) -> void
        {
            if (_emitted[n] == _now)
                return;
            _emitted[n] = _now;
            auto & node = _statement.nodes[n];
            auto distinct = node.kind == CountingNodeKind::Distinct;
            switch (_how[n]) {
            case How::No: throw ProofError{"hinting a node that is not refuted"};
            case How::ByP:
                _need_p_at_most_one = true;
                if (distinct)
                    _hints.push_back(_sub_gate_forward(n, _which[n]));
                break;
            case How::ByQ:
                if (_permitted) {
                    if (distinct)
                        for (auto & u : node.values)
                            _hints.push_back(_y_implies_x[_q][u]);
                    else
                        _hints.push_back(_y_implies_x[_q][_which[n]]);
                }
                if (distinct)
                    _hints.push_back(_sub_gate_forward(n, _which[n]));
                break;
            case How::ByBoth:
                _hints.push_back(_sub_gate_forward(n, _which[n]));
                break;
            case How::ByChild:
                hint(_which[n]);
                break;
            case How::ByChildren:
                for (auto & c : children_to_refute(n))
                    hint(c);
                if (auto s = _survivors.find(pair{n, _t}); s != _survivors.end() && s->second.line) {
                    _hints.push_back(s->second.line);
                    return;
                }
                break;
            }
            _hints.push_back(_forward[n]);
        }

    public:
        vector<pair<long, vector<long>>> lemmas_and_hints;

        RowRefuter(Proof & proof, const CountingStatement & statement, const vector<long> & forward,
            const vector<long> & y_at_most_one, const vector<vector<long>> & y_implies_x, const vector<vector<long>> & x_implies_y,
            std::function<auto(int, int)->long> sub_gate_forward, int root, long root_line) :
            _proof(proof),
            _statement(statement),
            _forward(forward),
            _y_at_most_one(y_at_most_one),
            _y_implies_x(y_implies_x),
            _x_implies_y(x_implies_y),
            _sub_gate_forward(move(sub_gate_forward)),
            _root(root),
            _root_line(root_line),
            _stamp(statement.nodes.size(), 0),
            _emitted(statement.nodes.size(), 0),
            _how(statement.nodes.size(), How::No),
            _which(statement.nodes.size(), -1)
        {
        }

        // Find which values each node can give p, if it says anything about p, and for an
        // and, which child says it. Children come before their parents. Nothing goes in the
        // proof here: the lemmas are derived as the rows need them.
        auto analyse(int p) -> void
        {
            if (p == _analysed)
                return;
            _analysed = p;
            _survivors.clear();
            _at_one_of.clear();

            auto & nodes = _statement.nodes;
            int size = nodes.size();
            if (_live.empty()) {
                _live.assign(size, 0);
                _live[_root] = 1;
                for (int n = size - 1; n >= 0; --n)
                    if (_live[n])
                        for (auto & c : nodes[n].children)
                            _live[c] = 1;
            }

            _says.assign(size, 0);
            _values.assign(size, {});
            _teller.assign(size, -1);
            for (int n = 0; n < size; ++n) {
                if (! _live[n])
                    continue;
                auto & node = nodes[n];
                switch (node.kind) {
                case CountingNodeKind::Cube:
                    if (auto at = value_in_cube(node, p); at != -1) {
                        _says[n] = 1;
                        _values[n] = {at};
                    }
                    break;
                case CountingNodeKind::Distinct:
                    if (auto where = std::ranges::find(node.variables, p); where != node.variables.end()) {
                        _says[n] = 1;
                        _values[n] = node.values;
                        std::ranges::sort(_values[n]);
                        _teller[n] = where - node.variables.begin();
                    }
                    break;
                case CountingNodeKind::And:
                    for (auto & c : node.children)
                        if (_says[c] && ! _says[n]) {
                            _says[n] = 1;
                            _values[n] = _values[c];
                            _teller[n] = c;
                        }
                    break;
                case CountingNodeKind::Or:
                    if (std::ranges::all_of(node.children, [&](int c) { return _says[c]; })) {
                        _says[n] = 1;
                        for (auto & c : node.children)
                            _values[n].insert(_values[n].end(), _values[c].begin(), _values[c].end());
                        std::ranges::sort(_values[n]);
                        auto rest = std::ranges::unique(_values[n]);
                        _values[n].erase(rest.begin(), rest.end());
                    }
                    break;
                }
            }
        }

        // The rows that rule out p being at t with q at t too, or if permitted is given, with
        // q at none of the values it marks, or nullopt if VeriPB is best left to find them.
        // Any lemmas this derives go into the core before it returns, so that a deletion that
        // follows can use them; so it must not be called inside a subproof. It is cheapest
        // with the rows for one p together, since moving to another p analyses it afresh.
        auto hints_for(int p, int t, int q, const vector<char> * permitted) -> optional<string>
        {
            analyse(p);
            auto result = find_hints(p, t, q, permitted);
            if (! _fresh.empty()) {
                _proof.emit_proof_directive("core id" + ids(_fresh) + " ;");
                _fresh.clear();
            }
            return result;
        }

    private:
        auto find_hints(int p, int t, int q, const vector<char> * permitted) -> optional<string>
        {
            _p = p;
            _t = t;
            _q = q;
            _permitted = permitted;
            ++_now;
            _visited = 0;
            _need_p_at_most_one = false;
            _hints.clear();
            if (! refuted(_root) || _visited > 4 * too_many_hints)
                return std::nullopt;
            hint(_root);
            if (_hints.size() > too_many_hints)
                return std::nullopt;
            string result = " " + to_string(_x_implies_y[p][t]);
            if (_need_p_at_most_one)
                result += " " + to_string(_y_at_most_one[p]);
            if (! permitted)
                result += " " + to_string(_x_implies_y[q][t]) + " " + to_string(_y_at_most_one[q]);
            return result + ids(_hints) + " " + to_string(_root_line);
        }
    };
}

auto SplitProof::statement() const -> const CountingStatement &
{
    if (! _imp->finished || ! _imp->keep_statement)
        throw std::logic_error{"the counting statement was not kept"};
    return _imp->statement;
}

auto SplitProof::finish(int root) -> void
{
    // Everything so far goes with every value of each of the free choices.
    vector<int> parts{root};
    for (int v = _imp->pattern_size; v < std::ssize(_imp->statement.domain_sizes); ++v) {
        vector<int> values(_imp->statement.domain_sizes[v]);
        std::iota(values.begin(), values.end(), 0);
        auto node = distinct({v}, values);
        if (_imp->proof) {
            rup({_imp->sub_gates[_imp->in_set_gates.at(pair{v, values})].name}, true);
            rup({g(node)}, true);
        }
        parts.push_back(node);
    }
    root = conjunction(move(parts));

    _imp->writer->finish(root);
    if (_imp->statement_file) {
        _imp->statement_stream.close();
        if (! _imp->statement_stream)
            throw ProofError{"Error writing counting statement to '" + *_imp->statement_file + "'"};
    }
    _imp->finished = true;
    if (_imp->keep_statement) {
        _imp->statement.root = root;
        for (int i = 0; i < std::ssize(_imp->statement.nodes); ++i)
            _imp->statement.nodes[i].count = _imp->writer->count(i);
    }
    if (! _imp->proof)
        return;

    auto & proof = *_imp->proof;
    auto x = [&](int p, int t) { return "x" + proof.variable_name(p, t); };
    auto n = _imp->pattern_size;

    proof.emit_proof_directive("setlvl 0;");
    auto root_line = proof.emit_proof_line("rup 1 " + gate(root) + " >= 1 ;");
    proof.emit_proof_directive("core id " + to_string(root_line) + " ;");

    // what the distinct nodes' sub-gates took from injectivity goes before it does
    if (! _imp->injectivity_lemmas.empty())
        proof.emit_proof_directive("del id" + ids(_imp->injectivity_lemmas) + " ;");

    // Most of a large target's values are never used: no solution puts this pattern vertex
    // there. So first, for each pattern vertex, rule all of those out at once: by unit
    // propagation from the root it is at one of the values the statement gives it, and adding
    // the at most one over y, and the copies, leaves every other x false. Every adjacency row
    // headed by one of these, and every injectivity pair with one, is then immediate, instead
    // of each needing a propagation through the whole statement.
    proof.emit_proof_directive("% values that no solution uses");
    auto used = _imp->used_values(root);
    vector<long> unused_line(n, 0);
    auto emit_unused = [&](int p) -> long {
        string at_used = "rup";
        for (auto & t : used[p])
            at_used += " 1 " + y(p, t);
        auto at_used_line = proof.emit_proof_line(at_used + " >= 1 ;");
        string line = "pol " + to_string(at_used_line) + " " + to_string(_imp->y_at_most_one[p]) + " +";
        for (int t = 0; t < _imp->target_size; ++t)
            if (! used[p].contains(t))
                line += " " + to_string(_imp->x_implies_y[p][t]) + " +";
        auto result = proof.emit_proof_line(line + " ;");
        return result;
    };
    for (int p = 0; p < n; ++p)
        if (std::ssize(used[p]) < _imp->target_size) {
            unused_line[p] = emit_unused(p);
            proof.emit_proof_directive("core id " + to_string(unused_line[p]) + " ;");
            proof.emit_proof_directive("del id " + to_string(unused_line[p] - 1) + " ;");
        }

    // Adjacency rows headed by an unused value go first, and are hinted: the input's rows are
    // often the reasons for what VeriPB has propagated at the root, so if it had to propagate
    // for each, it would first have to start again from nothing for most of them.
    proof.emit_proof_directive("% the root implies adjacency");
    for (auto & row : _imp->hom_proofs->model_adjacency_labels())
        if (! used[row.p].contains(row.t)) {
            proof.begin_deletion_subproof("del id " + row.label + " : : subproof");
            proof.emit_proof_line("rup >= 1 : -1 " + to_string(unused_line[row.p]) + " ;");
            proof.emit_proof_directive("qed : -1 ;");
        }

    // Every other adjacency row follows from the root: under the negated row, every cube that
    // puts its first vertex where the row says has its second vertex somewhere the row rules
    // out. The ones left to unhinted propagation go last, for the reason above.
    // The refuter derives its lemmas as these need them, outside the subproofs, and works a
    // pattern vertex at a time, so the rows go by their first vertex, and the injectivity
    // pairs' hints are found here too, for later.
    RowRefuter refuter(proof, _imp->statement, _imp->forward, _imp->y_at_most_one, _imp->y_implies_x, _imp->x_implies_y, [&](int node, int position) { return _imp->sub_gates[_imp->distinct_sub_gates.at(node).at(position)].forward; }, root, root_line);
    vector<vector<const ModelAdjacencyRow *>> rows_by_p(n);
    for (auto & row : _imp->hom_proofs->model_adjacency_labels())
        if (used[row.p].contains(row.t))
            rows_by_p[row.p].push_back(&row);
    // for (t, p, q) with p before q, both of them at t in some solution
    map<tuple<long, int, int>, optional<string>> pair_hints;

    vector<string> unhinted;
    vector<char> permitted(_imp->target_size, 0);
    for (int first = 0; first < n; ++first) {
        for (auto * row : rows_by_p[first]) {
            [[maybe_unused]] auto & [p, t, q, slot, label] = *row;
            auto & values = _imp->hom_proofs->model_adjacency_permitted(*row);
            for (auto & u : values)
                permitted[u] = 1;
            auto hints = refuter.hints_for(p, t, q, &permitted);
            for (auto & u : values)
                permitted[u] = 0;
            if (! hints) {
                unhinted.push_back(label);
                continue;
            }
            proof.begin_deletion_subproof("del id " + label + " : : subproof");
            proof.emit_proof_line("rup >= 1 : -1" + *hints + " ;");
            proof.emit_proof_directive("qed : -1 ;");
        }

        for (auto & [t, _] : proof.injectivity_labels())
            if (used[first].contains(t))
                for (int q = first + 1; q < n; ++q)
                    if (used[q].contains(t))
                        pair_hints.emplace(tuple{t, first, q}, refuter.hints_for(first, t, q, nullptr));
    }
    for (auto & label : unhinted)
        proof.emit_proof_directive("del id " + label + " ;");

    // Each injectivity row: for each pair of pattern vertices that some solution puts at t,
    // not both at t, which follows from the root. Within a cube that is immediate.
    // Across the components of a split, if two vertices could both be at t then t is in the
    // clash set, and the split never pairs two footprints that both put a vertex there. Then
    // recover the at most one from the pairs. The other vertices are not at t, as above.
    proof.emit_proof_directive("% the root implies injectivity");
    for (auto & [t, label] : proof.injectivity_labels()) {
        vector<int> here;
        for (int p = 0; p < n; ++p)
            if (used[p].contains(t))
                here.push_back(p);
        int k_here = here.size();
        string elsewhere;
        for (int p = 0; p < n; ++p)
            if (! used[p].contains(t))
                elsewhere += " " + to_string(unused_line[p]);
        if (k_here < 2) {
            // (with one pattern vertex, its row is trivial)
            proof.begin_deletion_subproof("del id " + label + " : : subproof");
            proof.emit_proof_line("rup >= 1 : -1" + elsewhere + " ;");
            proof.emit_proof_directive("qed : -1 ;");
            continue;
        }

        proof.begin_deletion_subproof("del id " + label + " : : subproof");
        auto negated = "@sneg" + to_string(t);
        proof.emit_proof_line(negated + " pol -1 ;");

        auto pair_label = [&](int i, int j) { return "@sp" + to_string(t) + "_" + to_string(here[i]) + "_" + to_string(here[j]); };
        for (int i = 0; i < k_here; ++i)
            for (int j = i + 1; j < k_here; ++j) {
                auto & hints = pair_hints.at(tuple{t, here[i], here[j]});
                proof.emit_proof_line(pair_label(i, j) + " rup 1 ~" + x(here[i], t) + " 1 ~" + x(here[j], t) + " >= 1" +
                    (hints ? " : ~" + *hints : string{}) + " ;");
            }

        // at most one, from the pairs, a vertex at a time
        proof.emit_proof_line("@samo" + to_string(t) + "_2 pol " + pair_label(0, 1) + " ;");
        for (int k = 2; k < k_here; ++k) {
            string line = "@samo" + to_string(t) + "_" + to_string(k + 1) + " pol @samo" + to_string(t) + "_" + to_string(k) + " " + to_string(k - 1) + " *";
            for (int i = 0; i < k; ++i)
                line += " " + pair_label(i, k) + " +";
            proof.emit_proof_line(line + " " + to_string(k) + " d ;");
        }
        proof.emit_proof_line("pol @samo" + to_string(t) + "_" + to_string(k_here) + " " + negated + " + ;");
        // that leaves one of the others at t, if there are any
        if (k_here < n)
            proof.emit_proof_line("rup >= 1 : -1" + elsewhere + " ;");
        proof.emit_proof_directive("qed : -1 ;");
    }

    // the same steps again show that those facts follow from what is left
    for (auto & [line, hints] : refuter.lemmas_and_hints | std::views::reverse) {
        proof.begin_deletion_subproof("del id " + to_string(line) + " : : subproof");
        proof.emit_proof_line("rup >= 1 : -1" + ids(hints) + " ;");
        proof.emit_proof_directive("qed : -1 ;");
    }
    for (int p = 0; p < n; ++p)
        if (unused_line[p]) {
            auto negated = proof.begin_deletion_subproof("del id " + to_string(unused_line[p]) + " : : subproof");
            auto again = emit_unused(p);
            proof.emit_proof_line("pol " + to_string(negated) + " " + to_string(again) + " + ;");
            proof.emit_proof_directive("qed : -1 ;");
        }

    // The exactly-one rows over x follow from the ones over y and the copies.
    proof.emit_proof_directive("% the exactly-one rows over x follow from the ones over y");
    for (int p = 0; p < n; ++p) {
        proof.emit_proof_directive("del id " + proof.at_least_one_value_label(p) + " ;");
        string at_most = "pol -1 " + to_string(_imp->y_at_most_one[p]) + " +";
        for (int t = 0; t < _imp->target_size; ++t)
            at_most += " " + to_string(_imp->x_implies_y[p][t]) + " +";
        proof.begin_deletion_subproof("del id " + proof.at_most_one_value_label(p) + " : : subproof");
        proof.emit_proof_line(at_most + " ;");
        proof.emit_proof_directive("qed : -1 ;");
    }

    // Now x is only in the copies: it leaves the preserved set, and then the copies go,
    // with x -> y as the witness.
    proof.emit_proof_directive("% x leaves the preserved set");
    for (int p = 0; p < n; ++p)
        for (int t = 0; t < _imp->target_size; ++t)
            proof.emit_proof_directive("preserved_rm " + x(p, t) + " : 1 " + y(p, t) + " >= 1 ;");
    for (int p = 0; p < n; ++p)
        for (int t = 0; t < _imp->target_size; ++t) {
            proof.emit_proof_directive("del id " + to_string(_imp->y_implies_x[p][t]) + " : " + x(p, t) + " -> " + y(p, t) + " ;");
            proof.emit_proof_directive("del id " + to_string(_imp->x_implies_y[p][t]) + " : " + x(p, t) + " -> " + y(p, t) + " ;");
        }

    finish_tagged(root, root_line);

    proof.emit_proof_directive("output EQUIENUMERABLE FILE ;");
    proof.emit_proof_directive("conclusion NONE ;");
    proof.emit_proof_directive("end pseudo-Boolean proof ;");
}

auto SplitProof::finish_tagged(int root, long root_line) -> void
{
    auto & proof = *_imp->proof;
    auto & statement = _imp->statement;
    statement.root = root;
    auto & nodes = statement.nodes;
    int size = nodes.size();
    auto & forward = _imp->forward;
    auto & backward = _imp->backward;
    auto & y_at_most_one = _imp->y_at_most_one;

    // Each node's parents, as (parent, position), in order of parent, so in the order of
    // its selectors. A shared node can have a great many.
    vector<vector<pair<int, int>>> parents(size);
    for (int p = 0; p < size; ++p)
        for (unsigned j = 0; j < nodes[p].children.size(); ++j)
            parents[nodes[p].children[j]].emplace_back(p, j);
    // the root's activity is its gate's, and not any selector's
    if (! parents[root].empty())
        throw ProofError{"the statement's root, node " + to_string(root) + ", has a parent"};
    auto selector = [&](int p, int j) { return CountingNodeKind::And == nodes[p].kind ? a(p) : t(p, j); };
    auto selector_index = [&](int c, int p, int j) {
        auto index = std::ranges::lower_bound(parents[c], pair{p, j}) - parents[c].begin();
        if (index == std::ssize(parents[c]) || parents[c][index] != pair{p, j})
            throw ProofError{"node " + to_string(c) + " has no parent " + to_string(p) + " at position " + to_string(j)};
        return index;
    };
    auto selectors = [&](int i) {
        string result;
        for (auto & [p, j] : parents[i])
            result += "1 " + selector(p, j) + " ";
        return result + ">= 1";
    };

    auto & sub_gates = _imp->sub_gates;
    proof.emit_proof_directive("% the tagged formula: gates, and distinct nodes' sub-gates, join the preserved set, for now");
    for (auto & sub : sub_gates)
        proof.emit_proof_directive("preserved_add " + sub.name + " : " + sub.constraint + " ;");
    for (int i = 0; i < size; ++i)
        proof.emit_proof_directive("preserved_add " + g(i) + " : " + gate_definition(i, nodes[i], _imp->sub_gate_names(i)).constraint + " ;");

    // Activity and tags, top down, each defined from the gates. The root is active when
    // its gate holds, any other node when one of its selectors is, and a tag when its or
    // is active and its child's gate holds. Deleting each tag's "if" row, later, is where
    // the or's children are shown to be disjoint.
    proof.emit_proof_directive("% activity and tags, top down");
    long root_zero = 0, root_one = 0;
    vector<long> zero(size);
    vector<vector<long>> one(size), tag_zero(size), tag_child(size), tag_if(size);
    for (int i = size - 1; i >= 0; --i) {
        if (i == root) {
            root_zero = proof.emit_proof_line("red 1 ~" + a(i) + " 1 " + g(i) + " >= 1 : " + a(i) + " -> 0 ;");
            root_one = proof.emit_proof_line("red 1 " + a(i) + " 1 ~" + g(i) + " >= 1 : " + a(i) + " -> 1 ;");
            proof.emit_proof_directive("core id " + to_string(root_zero) + " " + to_string(root_one) + " ;");
            proof.emit_proof_directive("preserved_add " + a(i) + " : 1 " + g(i) + " >= 1 ;");
        }
        else {
            string row = "1 ~" + a(i);
            for (auto & [p, j] : parents[i])
                row += " 1 " + selector(p, j);
            zero[i] = proof.emit_proof_line("red " + row + " >= 1 : " + a(i) + " -> 0 ;");
            for (auto & [p, j] : parents[i])
                one[i].push_back(proof.emit_proof_line("red 1 " + a(i) + " 1 ~" + selector(p, j) + " >= 1 : " + a(i) + " -> 1 ;"));
            proof.emit_proof_directive("core id " + to_string(zero[i]) + ids(one[i]) + " ;");
            proof.emit_proof_directive("preserved_add " + a(i) + " : " + selectors(i) + " ;");
        }

        if (CountingNodeKind::Or == nodes[i].kind)
            for (unsigned j = 0; j < nodes[i].children.size(); ++j) {
                auto c = nodes[i].children[j];
                tag_zero[i].push_back(proof.emit_proof_line("red 1 ~" + t(i, j) + " 1 " + a(i) + " >= 1 : " + t(i, j) + " -> 0 ;"));
                tag_child[i].push_back(proof.emit_proof_line("red 1 ~" + t(i, j) + " 1 " + g(c) + " >= 1 : " + t(i, j) + " -> 0 ;"));
                tag_if[i].push_back(proof.emit_proof_line("red 1 " + t(i, j) + " 1 ~" + a(i) + " 1 ~" + g(c) + " >= 1 : " + t(i, j) + " -> 1 ;"));
                proof.emit_proof_directive("core id " + to_string(tag_zero[i][j]) + " " + to_string(tag_child[i][j]) + " " + to_string(tag_if[i][j]) + " ;");
                proof.emit_proof_directive("preserved_add " + t(i, j) + " : 1 " + a(i) + " 1 " + g(c) + " >= 2 ;");
            }
    }

    // An active node's gate holds: through a parent's tag, or an and parent's own activity
    // and gate.
    proof.emit_proof_directive("% activity implies the gate, top down");
    vector<long> active(size);
    active[root] = root_zero;
    for (int i = size - 1; i >= 0; --i) {
        if (i == root)
            continue;
        vector<long> hints;
        for (auto & [p, j] : parents[i]) {
            if (CountingNodeKind::And == nodes[p].kind) {
                hints.push_back(forward[p]);
                hints.push_back(active[p]);
            }
            else
                hints.push_back(tag_child[p][j]);
        }
        hints.push_back(zero[i]);
        active[i] = proof.emit_proof_line("rup 1 ~" + a(i) + " 1 " + g(i) + " >= 1 : ~" + ids(hints) + " ;");
        proof.emit_proof_directive("core id " + to_string(active[i]) + " ;");
    }

    proof.emit_proof_directive("% an active cube's literals hold");
    vector<vector<long>> cube_rows(size);
    for (int i = 0; i < size; ++i)
        if (CountingNodeKind::Cube == nodes[i].kind) {
            for (auto & [u, v] : nodes[i].assignment)
                cube_rows[i].push_back(proof.emit_proof_line("rup 1 ~" + a(i) + " 1 " + y(u, v) + " >= 1 : ~ " + to_string(active[i]) + " " + to_string(forward[i]) + " ;"));
            if (! cube_rows[i].empty())
                proof.emit_proof_directive("core id" + ids(cube_rows[i]) + " ;");
        }

    // An active distinct node's vertices are each at one of its values, from its sub-gate
    // "in the set", and at most one is at each value, from its at-most-one sub-gate, which
    // is a cutting planes step.
    proof.emit_proof_directive("% an active distinct node's rows hold");
    vector<vector<long>> distinct_in(size), distinct_at_most(size);
    vector<long> scratch;
    for (int i = 0; i < size; ++i)
        if (CountingNodeKind::Distinct == nodes[i].kind) {
            auto & sub = _imp->distinct_sub_gates.at(i);
            auto & variables = nodes[i].variables;
            auto k = variables.size();
            for (unsigned j = 0; j < k; ++j) {
                string row = "1 ~" + a(i);
                for (auto & value : nodes[i].values)
                    row += " 1 " + y(variables[j], value);
                distinct_in[i].push_back(proof.emit_proof_line("rup " + row + " >= 1 : ~ " + to_string(active[i]) + " " + to_string(forward[i]) + " " + to_string(sub_gates[sub[j]].forward) + " ;"));
            }
            if (k >= 2)
                for (unsigned j = 0; j < nodes[i].values.size(); ++j) {
                    auto & m = sub_gates[sub[k + j]];
                    auto holds = proof.emit_proof_line("rup 1 ~" + a(i) + " 1 " + m.name + " >= 1 : ~ " + to_string(active[i]) + " " + to_string(forward[i]) + " ;");
                    scratch.push_back(holds);
                    distinct_at_most[i].push_back(proof.emit_proof_line("pol " + to_string(holds) + " " + to_string(k - 1) + " * " + to_string(m.forward) + " + ;"));
                }
            vector<long> rows = distinct_in[i];
            rows.insert(rows.end(), distinct_at_most[i].begin(), distinct_at_most[i].end());
            proof.emit_proof_directive("core id" + ids(rows) + " ;");
        }
    if (! scratch.empty())
        proof.emit_proof_directive("del id" + ids(scratch) + " ;");

    // For each or, each child's lemma about the vertex that tells the children apart: that it
    // is at the child's value, or for a child at none of the others' values, that it is not at
    // each of them. (Not "it is at one of the rest", which would name most of the target.)
    proof.emit_proof_directive("% what each or's children do to the vertex that tells them apart");
    VertexLemmas lemmas(proof, statement, forward, y_at_most_one);
    map<int, vector<long>> vertex_lemma;
    map<int, vector<vector<long>>> not_lemmas;
    map<int, vector<int>> named_values;
    for (auto & [i, separator] : _imp->separators) {
        auto & [v, values] = separator;
        vector<int> named;
        for (auto & value : values)
            if (-1 != value)
                named.push_back(value);
        std::ranges::sort(named);
        named_values[i] = named;
        for (unsigned j = 0; j < values.size(); ++j) {
            auto c = nodes[i].children[j];
            not_lemmas[i].emplace_back();
            if (-1 != values[j])
                vertex_lemma[i].push_back(lemmas.get(c, {VertexLemmas::Fact::Is, v, values[j]}));
            else {
                vertex_lemma[i].push_back(0);
                for (auto & value : named)
                    not_lemmas[i].back().push_back(lemmas.get(c, {VertexLemmas::Fact::Not, v, value}));
            }
        }
    }

    // The tagged formula's own rows: the root is active, and each active or has exactly
    // one tag. (The rest are already the definitions' rows.) The at-most-one is one
    // cutting planes step, over each tag's child's lemma and the at-most-one on the vertex,
    // weakened to these values. If one child is at none of the others' values, its tag
    // excludes each of theirs, and another step adds it in.
    proof.emit_proof_directive("% the root is active, and each active or has exactly one tag");
    auto root_active = proof.emit_proof_line("rup 1 " + a(root) + " >= 1 : ~ " + to_string(root_line) + " " + to_string(root_one) + " ;");
    proof.emit_proof_directive("core id " + to_string(root_active) + " ;");
    vector<long> at_least_one_tag(size);
    for (int i = 0; i < size; ++i) {
        if (CountingNodeKind::Or != nodes[i].kind)
            continue;
        auto & children = nodes[i].children;
        string row = "1 ~" + a(i);
        for (unsigned j = 0; j < children.size(); ++j)
            row += " 1 " + t(i, j);
        at_least_one_tag[i] = proof.emit_proof_line("rup " + row + " >= 1 : ~ " + to_string(active[i]) + " " + to_string(forward[i]) + ids(tag_if[i]) + " ;");
        proof.emit_proof_directive("core id " + to_string(at_least_one_tag[i]) + " ;");

        auto & [v, values] = _imp->separators.at(i);
        auto & named = named_values.at(i);
        auto k = named.size();
        optional<unsigned> rest;
        map<int, long> tag_rows;
        for (unsigned j = 0; j < children.size(); ++j)
            if (-1 == values[j])
                rest = j;
            else
                tag_rows.emplace(values[j], proof.emit_proof_line("rup 1 ~" + t(i, j) + " 1 " + y(v, values[j]) + " >= 1 : ~ " + to_string(tag_child[i][j]) + " " + to_string(vertex_lemma[i][j]) + " ;"));

        long at_most_one_tag = 0;
        if (k >= 2) {
            string at_most = "ia";
            for (auto & value : named)
                at_most += " 1 ~" + y(v, value);
            string sum = "pol " + to_string(proof.emit_proof_line(at_most + " >= " + to_string(k - 1) + " : " + to_string(y_at_most_one[v]) + " ;"));
            for (auto & [_, line] : tag_rows)
                sum += " " + to_string(line) + " +";
            at_most_one_tag = proof.emit_proof_line(sum + " ;");
        }
        if (rest) {
            vector<long> pairs;
            for (unsigned j = 0; j < children.size(); ++j)
                if (j != *rest) {
                    auto which = std::ranges::lower_bound(named, values[j]) - named.begin();
                    pairs.push_back(proof.emit_proof_line("rup 1 ~" + t(i, *rest) + " 1 ~" + t(i, j) + " >= 1 : ~ " +
                        to_string(tag_child[i][*rest]) + " " + to_string(not_lemmas[i][*rest][which]) + " " + to_string(tag_rows.at(values[j])) + " ;"));
                }
            if (pairs.size() >= 2) {
                string sum = "pol " + to_string(at_most_one_tag) + " " + to_string(k - 1) + " *";
                for (auto & line : pairs)
                    sum += " " + to_string(line) + " +";
                at_most_one_tag = proof.emit_proof_line(sum + " " + to_string(k) + " d ;");
            }
            else
                at_most_one_tag = pairs.at(0);
        }
        proof.emit_proof_directive("core id " + to_string(at_most_one_tag) + " ;");
    }

    // Everything else goes. Each deletion is checked, with a one-line subproof.
    auto del = [&](long line, const vector<long> & hints) {
        proof.begin_deletion_subproof("del id " + to_string(line) + " : : subproof");
        proof.emit_proof_line("rup >= 1 : -1" + ids(hints) + " ;");
        proof.emit_proof_directive("qed : -1 ;");
    };

    // An active or whose child holds has tagged that child, since the tag it has chosen is
    // on a child that puts the vertex somewhere else.
    proof.emit_proof_directive("% each or's children are disjoint");
    for (auto & [i, separator] : _imp->separators) {
        auto & [v, values] = separator;
        for (unsigned j = 0; j < values.size(); ++j) {
            vector<long> hints;
            if (-1 != values[j])
                hints = {vertex_lemma[i][j], y_at_most_one[v]};
            else
                hints = not_lemmas[i][j];
            for (unsigned k = 0; k < values.size(); ++k)
                if (k != j) {
                    if (-1 == values[k]) {
                        auto & named = named_values.at(i);
                        hints.push_back(not_lemmas[i][k][std::ranges::lower_bound(named, values[j]) - named.begin()]);
                    }
                    else
                        hints.push_back(vertex_lemma[i][k]);
                    hints.push_back(tag_child[i][k]);
                }
            hints.push_back(at_least_one_tag[i]);
            del(tag_if[i][j], hints);
        }
    }

    proof.emit_proof_directive("% the root's gate, and its activity's definition");
    del(root_line, {root_active, root_zero});
    del(root_one, {root_active});

    proof.emit_proof_directive("% the lemmas about vertices, top down");
    for (auto & [line, hints] : lemmas.lemmas_and_hints | std::views::reverse)
        del(line, hints);

    proof.emit_proof_directive("% a tag implies its child's gate");
    for (int i = 0; i < size; ++i)
        for (unsigned j = 0; j < tag_child[i].size(); ++j) {
            auto c = nodes[i].children[j];
            del(tag_child[i][j], {one[c][selector_index(c, i, j)], active[c]});
        }

    // Top down, so that each node's children still have theirs: an active cube's literals
    // hold, so its gate does; an active and's children are active; an active or has a tag,
    // whose child is active.
    proof.emit_proof_directive("% activity implies the gate, top down");
    for (int i = size - 1; i >= 0; --i) {
        vector<long> hints;
        switch (nodes[i].kind) {
        case CountingNodeKind::Cube:
            hints = cube_rows[i];
            hints.push_back(backward[i]);
            break;
        case CountingNodeKind::And:
            for (unsigned j = 0; j < nodes[i].children.size(); ++j) {
                auto c = nodes[i].children[j];
                hints.push_back(one[c][selector_index(c, i, j)]);
                hints.push_back(active[c]);
            }
            hints.push_back(backward[i]);
            break;
        case CountingNodeKind::Or:
            hints.push_back(backward[i]);
            for (unsigned j = 0; j < nodes[i].children.size(); ++j) {
                auto c = nodes[i].children[j];
                hints.push_back(active[c]);
                hints.push_back(one[c][selector_index(c, i, j)]);
            }
            hints.push_back(at_least_one_tag[i]);
            break;
        case CountingNodeKind::Distinct: {
            // each sub-gate holds, from the node's rows, and then so does its gate
            auto & sub = _imp->distinct_sub_gates.at(i);
            auto k = nodes[i].variables.size();
            auto negated = proof.begin_deletion_subproof("del id " + to_string(active[i]) + " : : subproof");
            vector<long> lemmas;
            for (unsigned j = 0; j < k; ++j)
                lemmas.push_back(proof.emit_proof_line("rup 1 ~" + a(i) + " 1 " + sub_gates[sub[j]].name + " >= 1 : ~ " +
                    to_string(distinct_in[i][j]) + " " + to_string(sub_gates[sub[j]].backward) + " ;"));
            for (unsigned j = 0; j < distinct_at_most[i].size(); ++j)
                lemmas.push_back(proof.emit_proof_line("pol " + to_string(sub_gates[sub[k + j]].backward) + " " + to_string(distinct_at_most[i][j]) + " + s ;"));
            proof.emit_proof_line("rup >= 1 : " + to_string(negated) + ids(lemmas) + " " + to_string(backward[i]) + " ;");
            proof.emit_proof_directive("qed : -1 ;");
            continue;
        }
        }
        del(active[i], hints);
    }

    // The activity variables are determined by the tags, and the gates by y, so neither
    // needs to be preserved. Activity goes bottom up, since each is defined by its parents'
    // selectors, and the root's is always true; then the gates, top down; then their
    // definitions, with witnesses.
    proof.emit_proof_directive("% activity and gates leave the preserved set");
    for (int i = 0; i < size; ++i)
        if (i != root)
            proof.emit_proof_directive("preserved_rm " + a(i) + " : " + selectors(i) + " ;");
    proof.emit_proof_directive("preserved_rm " + a(root) + " : >= 0 ;");
    for (int i = size - 1; i >= 0; --i)
        proof.emit_proof_directive("preserved_rm " + g(i) + " : " + gate_definition(i, nodes[i], _imp->sub_gate_names(i)).constraint + " ;");
    for (auto & sub : sub_gates | std::views::reverse)
        proof.emit_proof_directive("preserved_rm " + sub.name + " : " + sub.constraint + " ;");
    for (int i = size - 1; i >= 0; --i) {
        proof.emit_proof_directive("del id " + to_string(backward[i]) + " : " + g(i) + " -> 1 ;");
        if (forward[i])
            proof.emit_proof_directive("del id " + to_string(forward[i]) + " : " + g(i) + " -> 0 ;");
    }
    for (auto & sub : sub_gates | std::views::reverse) {
        proof.emit_proof_directive("del id " + to_string(sub.backward) + " : " + sub.name + " -> 1 ;");
        proof.emit_proof_directive("del id " + to_string(sub.forward) + " : " + sub.name + " -> 0 ;");
    }
}
