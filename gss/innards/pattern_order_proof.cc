#include <gss/innards/pattern_order_proof.hh>
#include <gss/innards/proof.hh>

#include <functional>
#include <map>
#include <stdexcept>
#include <tuple>

using namespace gss;
using namespace gss::innards;

using std::function;
using std::map;
using std::move;
using std::pair;
using std::string;
using std::to_string;
using std::tuple;
using std::vector;

namespace
{
    using Literals = vector<string>;

    auto negate(const string & literal) -> string
    {
        return literal[0] == '~' ? literal.substr(1) : "~" + literal;
    }

    auto negate(const Literals & literals) -> Literals
    {
        Literals result;
        for (auto & l : literals)
            result.push_back(negate(l));
        return result;
    }

    // at least k of these
    auto at_least(unsigned long k, const Literals & literals) -> string
    {
        string result;
        for (auto & l : literals)
            result += "1 " + l + " ";
        return result + ">= " + to_string(k);
    }

    auto clause(const Literals & literals) -> string
    {
        return at_least(1, literals);
    }

    // What hints or a pol cite: several of these, each a label or a line number.
    class Cite
    {
    private:
        string _text;

    public:
        auto add(const string & row) -> Cite &
        {
            _text += " " + row;
            return *this;
        }

        auto add(long line) -> Cite &
        {
            return add(to_string(line));
        }

        auto add(const vector<long> & lines) -> Cite &
        {
            for (auto & l : lines)
                add(l);
            return *this;
        }

        auto text() const -> const string &
        {
            return _text;
        }
    };

    // The two halves of a definition.
    struct Definition
    {
        long forward = 0, backward = 0;
    };

    // See prove_lowest_in_orbit. In what follows, the members of the orbit are numbered, with the
    // vertex itself as 0. Class i is the mappings where member i is lowest, old(p, t) and
    // now(p, t) are the variables for p being at t, and the automorphism for class i takes
    // pattern vertex p to moved(i, p), so in class i, now(p, t) is old(moved(i, p), t).
    //
    // Every rup is hinted, and a deletion can only use what is in the core, so what will be
    // needed for one is put there first.
    class OrbitProof
    {
    private:
        Proof & _proof;
        const MappingConstraints & _before;
        const vector<vector<string>> _now;
        const vector<string> & _index;
        const LowestInOrbit & _lowest;
        const string _unique;

        int _classes, _pattern_size, _target_size;
        unsigned _vertex;
        vector<unsigned> _members;
        // by class, and -1 for not in the orbit
        vector<Permutation> _moved, _moved_back;
        vector<int> _member_number;

        map<tuple<long, int, int>, int> _implications_by_ends;

        // _none_below: for t at least 1, no member of the orbit is below t, by t. _lowest_at:
        // member i is at t, and is lowest. The index variables are ors over those. _both: in
        // class i, and now(p, t). _now_definitions are as ors over those.
        vector<Definition> _none_below, _index_definitions, _now_definitions;
        vector<vector<Definition>> _lowest_at;
        vector<vector<Definition>> _both;

        long _some_class = 0, _one_class = 0;

        // What the above are in terms of the new variables. _both_implies: both of the class and
        // now(p, t). _both_if: the other way round. Likewise for _lowest_at, with now(vertex, t).
        vector<vector<long>> _both_implies, _both_if, _lowest_at_implies, _lowest_at_if;
        // _some_from: if none is below t then the vertex is at t or above. _none_below_if: if it
        // is, then none is below t, as one constraint. _not_below: if none is below t, then the
        // vertex is at no value below t, as one constraint.
        vector<long> _some_from, _none_below_if, _not_below;
        // By member from 1, then t: if it is at t then the vertex is below.
        vector<vector<long>> _below_if;
        // For the old variables: each implies one of _both, and is implied by each.
        vector<long> _old_implies, _old_if;

        MappingConstraints _after;

        auto pair_number(int p, int t) const -> int
        {
            return p * _target_size + t;
        }

        auto old(int p, int t) const -> const string &
        {
            return _before.variables[p][t];
        }

        auto now(int p, int t) const -> const string &
        {
            return _now[p][t];
        }

        auto both(int i, int p, int t) const -> string
        {
            return "sb" + _unique + "_" + to_string(i) + "_" + to_string(p) + "_" + to_string(t);
        }

        auto none_below(int t) const -> string
        {
            return "sn" + _unique + "_" + to_string(t);
        }

        auto lowest_at(int i, int t) const -> string
        {
            return "sl" + _unique + "_" + to_string(i) + "_" + to_string(t);
        }

        auto rup(const Literals & literals, const Cite & hints) -> long
        {
            return _proof.emit_proof_line("rup " + clause(literals) + " : ~" + hints.text() + " ;");
        }

        auto rup(const string & constraint, const Cite & hints) -> long
        {
            return _proof.emit_proof_line("rup " + constraint + " : ~" + hints.text() + " ;");
        }

        auto pol(const string & steps) -> long
        {
            return _proof.emit_proof_line("pol " + steps + " ;");
        }

        auto to_core(const vector<long> & lines) -> void
        {
            Cite all;
            for (auto & l : lines)
                if (l)
                    all.add(l);
            if (! all.text().empty())
                _proof.emit_proof_directive("core id" + all.text() + " ;");
        }

        auto forget(const vector<long> & lines) -> void
        {
            if (! lines.empty())
                _proof.emit_proof_directive("del id" + Cite{}.add(lines).text() + " ;");
        }

        // Each definition also joins the preserved set, for now.
        auto define_and(const string & name, const Literals & literals) -> Definition
        {
            auto k = literals.size();
            Definition result;
            result.forward = _proof.emit_proof_line("red " + to_string(k) + " ~" + name + " " + at_least(k, literals) + " : " + name + " -> 0 ;");
            result.backward = _proof.emit_proof_line("red 1 " + name + " " + clause(negate(literals)) + " : " + name + " -> 1 ;");
            to_core({result.forward, result.backward});
            _proof.emit_proof_directive("preserved_add " + name + " : " + at_least(k, literals) + " ;");
            return result;
        }

        auto define_or(const string & name, const Literals & literals) -> Definition
        {
            auto k = literals.size();
            Definition result;
            result.forward = _proof.emit_proof_line("red 1 ~" + name + " " + clause(literals) + " : " + name + " -> 0 ;");
            result.backward = _proof.emit_proof_line("red " + to_string(k) + " " + name + " " + at_least(k, negate(literals)) + " : " + name + " -> 1 ;");
            to_core({result.forward, result.backward});
            _proof.emit_proof_directive("preserved_add " + name + " : " + clause(literals) + " ;");
            return result;
        }

        // Derive a constraint that is not a clause, in a subproof that is given the line that says
        // that it does not hold.
        auto by_contradiction(const string & constraint, const function<auto(long)->void> & subproof) -> long
        {
            subproof(_proof.begin_subproof("pbc " + constraint + " : subproof"));
            return _proof.end_subproof_with_result();
        }

        auto delete_checked(const string & row, const function<auto(long)->void> & subproof) -> void
        {
            subproof(_proof.begin_deletion_subproof("del id " + row + " : : subproof"));
            _proof.emit_proof_directive("qed : -1 ;");
        }

        auto delete_checked(long line, const Cite & hints) -> void
        {
            delete_checked(to_string(line), [&](long negated) {
                _proof.emit_proof_line("rup >= 1 : " + to_string(negated) + hints.text() + " ;");
            });
        }

        // Delete a definition that nothing else mentions.
        auto delete_with_witness(const string & name, long forward, long backward) -> void
        {
            _proof.emit_proof_directive("del id " + to_string(backward) + " : " + name + " -> 1 ;");
            _proof.emit_proof_directive("del id " + to_string(forward) + " : " + name + " -> 0 ;");
        }

        // What puts p at t in the old mapping.
        auto ways(int p, int t) const -> Literals
        {
            Literals result;
            for (int i = 0; i < _classes; ++i)
                result.push_back(both(i, _moved_back[i][p], t));
            return result;
        }

        // none_below(t) gives that no member is at anything below t, and none_below for all of those
        auto cite_all_below(Cite & cite, int t) const -> void
        {
            for (int u = t; u >= 1; --u)
                cite.add(_none_below[u].forward);
        }

        // if not none_below(t), then nor for anything above it
        auto cite_all_above(Cite & cite, int t) const -> void
        {
            for (int u = t + 1; u < _target_size; ++u)
                cite.add(_none_below[u].forward);
        }

        auto define() -> void
        {
            _none_below.resize(_target_size);
            for (int t = 1; t < _target_size; ++t) {
                Literals parts;
                if (t > 1)
                    parts.push_back(none_below(t - 1));
                for (auto & m : _members)
                    parts.push_back("~" + old(m, t - 1));
                _none_below[t] = define_and(none_below(t), parts);
            }

            _lowest_at.assign(_classes, vector<Definition>(_target_size));
            for (int i = 0; i < _classes; ++i)
                for (int t = 0; t < _target_size; ++t) {
                    Literals parts{old(_members[i], t)};
                    if (t > 0)
                        parts.push_back(none_below(t));
                    _lowest_at[i][t] = define_and(lowest_at(i, t), parts);
                }

            for (int i = 0; i < _classes; ++i) {
                Literals parts;
                for (int t = 0; t < _target_size; ++t)
                    parts.push_back(lowest_at(i, t));
                _index_definitions.push_back(define_or(_index[i], parts));
            }

            _both.assign(_classes, vector<Definition>(_pattern_size * _target_size));
            for (int i = 0; i < _classes; ++i)
                for (int p = 0; p < _pattern_size; ++p)
                    for (int t = 0; t < _target_size; ++t)
                        _both[i][pair_number(p, t)] = define_and(both(i, p, t), {_index[i], old(_moved[i][p], t)});

            for (int p = 0; p < _pattern_size; ++p)
                for (int t = 0; t < _target_size; ++t) {
                    Literals parts;
                    for (int i = 0; i < _classes; ++i)
                        parts.push_back(both(i, p, t));
                    _now_definitions.push_back(define_or(now(p, t), parts));
                }
        }

        auto exactly_one_class() -> void
        {
            // If no member is lowest, then going up through the values, none is at each of them.
            Cite hints;
            for (auto & d : _index_definitions)
                hints.add(d.backward);
            for (int t = 0; t < _target_size; ++t) {
                for (int i = 0; i < _classes; ++i)
                    hints.add(_lowest_at[i][t].backward);
                if (t + 1 < _target_size)
                    hints.add(_none_below[t + 1].backward);
            }
            hints.add(_before.at_least_one_value[_vertex]);
            _some_class = rup(_index, hints);

            // For each t, if it is the lowest value that any member is at, then any class that
            // holds puts its member there, and injectivity leaves only one.
            vector<long> one_if_lowest_is;
            for (int t = 0; t < _target_size; ++t) {
                Literals not_t;
                if (t > 0)
                    not_t.push_back("~" + none_below(t));
                if (t + 1 < _target_size)
                    not_t.push_back(none_below(t + 1));
                string sum = _before.injectivity[t];
                vector<long> each;
                for (int i = 0; i < _classes; ++i) {
                    auto literals = not_t;
                    literals.push_back("~" + _index[i]);
                    literals.push_back(old(_members[i], t));
                    Cite cite;
                    cite_all_below(cite, t);
                    cite_all_above(cite, t + 1);
                    for (int u = 0; u < _target_size; ++u)
                        cite.add(_lowest_at[i][u].forward);
                    cite.add(_index_definitions[i].forward);
                    each.push_back(rup(literals, cite));
                    sum += " " + to_string(each.back()) + " +";
                }
                for (int p = 0; p < _pattern_size; ++p)
                    if (-1 == _member_number[p])
                        sum += " " + old(p, t) + " w";
                one_if_lowest_is.push_back(pol(sum));
                forget(each);
            }

            // There is a lowest value, so if two classes hold then none of them can be it.
            _one_class = by_contradiction(at_least(_classes - 1, negate(_index)), [&](long negated) {
                Cite none_is;
                for (auto & l : one_if_lowest_is)
                    none_is.add(pol(to_string(l) + " " + to_string(negated) + " + s"));
                _proof.emit_proof_line("rup >= 1 :" + none_is.text() + " ;");
            });
            forget(one_if_lowest_is);
            to_core({_some_class, _one_class});
        }

        auto classes_choose_what_is_now() -> void
        {
            auto size = _pattern_size * _target_size;
            _both_implies.assign(_classes, vector<long>(size));
            _both_if.assign(_classes, vector<long>(size));
            for (int i = 0; i < _classes; ++i)
                for (int p = 0; p < _pattern_size; ++p)
                    for (int t = 0; t < _target_size; ++t) {
                        auto a = pair_number(p, t);
                        _both_implies[i][a] = rup("2 ~" + both(i, p, t) + " 1 " + _index[i] + " 1 " + now(p, t) + " >= 2",
                            Cite{}.add(_both[i][a].forward).add(_now_definitions[a].backward));
                    }
            for (int p = 0; p < _pattern_size; ++p)
                for (int t = 0; t < _target_size; ++t) {
                    auto a = pair_number(p, t);
                    for (int i = 0; i < _classes; ++i) {
                        Cite hints;
                        hints.add(_one_class);
                        for (int j = 0; j < _classes; ++j)
                            if (j != i)
                                hints.add(_both[j][a].forward);
                        hints.add(_now_definitions[a].forward);
                        _both_if[i][a] = rup(Literals{both(i, p, t), "~" + _index[i], "~" + now(p, t)}, hints);
                    }
                }
            for (int i = 0; i < _classes; ++i) {
                to_core(_both_implies[i]);
                to_core(_both_if[i]);
            }
        }

        // In class i, an at most one constraint over old variables is one over the new ones, so as
        // it is in every class, it is anyway.
        auto at_most_one_now(const string & constraint_over_now, const vector<pair<int, int>> & over,
            const function<auto(int)->string> & image) -> string
        {
            vector<long> by_class;
            for (int i = 0; i < _classes; ++i) {
                auto sum = image(i);
                for (auto & [p, t] : over) {
                    auto a = pair_number(p, t);
                    sum += " " + to_string(_both_if[i][a]) + " + " + to_string(_both[i][a].forward) + " " + _index[i] + " w s +";
                }
                by_class.push_back(pol(sum));
            }
            auto result = by_contradiction(constraint_over_now, [&](long negated) {
                Cite not_in;
                for (auto & l : by_class)
                    not_in.add(pol(to_string(l) + " " + to_string(negated) + " + s"));
                _proof.emit_proof_line("rup >= 1 : " + to_string(_some_class) + not_in.text() + " ;");
            });
            to_core({result});
            forget(by_class);
            return to_string(result);
        }

        // The same for a clause, which is that if the first is not so then one of the rest is.
        auto clause_now(const vector<pair<int, int>> & if_these, const vector<pair<int, int>> & then_one_of,
            const function<auto(int)->string> & image) -> string
        {
            Literals literals;
            for (auto & [p, t] : if_these)
                literals.push_back("~" + now(p, t));
            for (auto & [p, t] : then_one_of)
                literals.push_back(now(p, t));

            vector<long> by_class;
            for (int i = 0; i < _classes; ++i) {
                Cite hints;
                for (auto & [p, t] : if_these)
                    hints.add(_both_if[i][pair_number(p, t)]).add(_both[i][pair_number(p, t)].forward);
                for (auto & [p, t] : then_one_of)
                    hints.add(_both_implies[i][pair_number(p, t)]).add(_both[i][pair_number(p, t)].backward);
                hints.add(image(i));
                auto in_class = literals;
                in_class.push_back("~" + _index[i]);
                by_class.push_back(rup(in_class, hints));
            }
            auto result = rup(literals, Cite{}.add(by_class).add(_some_class));
            to_core({result});
            forget(by_class);
            return to_string(result);
        }

        auto pairs_for_vertex(int p) const -> vector<pair<int, int>>
        {
            vector<pair<int, int>> result;
            for (int t = 0; t < _target_size; ++t)
                result.emplace_back(p, t);
            return result;
        }

        auto pairs_for_value(int t) const -> vector<pair<int, int>>
        {
            vector<pair<int, int>> result;
            for (int p = 0; p < _pattern_size; ++p)
                result.emplace_back(p, t);
            return result;
        }

        static auto pairs_for_permitted(const MappingConstraints::Implications & implications, int t) -> vector<pair<int, int>>
        {
            vector<pair<int, int>> result;
            for (auto & u : *implications.permitted[t])
                result.emplace_back(implications.q, int(u));
            return result;
        }

        auto implications_between(long kind, int p, int q) const -> int
        {
            auto where = _implications_by_ends.find(tuple{kind, p, q});
            if (where == _implications_by_ends.end())
                throw ProofError{"a pattern symmetry does not preserve the model"};
            return where->second;
        }

        auto constraints_hold_now() -> void
        {
            _after.variables = _now;
            for (int p = 0; p < _pattern_size; ++p) {
                auto over = pairs_for_vertex(p);
                _after.at_least_one_value.push_back(clause_now({}, over, [&](int i) { return _before.at_least_one_value[_moved[i][p]]; }));
                _after.at_most_one_value.push_back(at_most_one_now(at_least(_target_size - 1, negate(_now[p])), over,
                    [&](int i) { return _before.at_most_one_value[_moved[i][p]]; }));
            }
            for (int t = 0; t < _target_size; ++t) {
                Literals at_t;
                for (int p = 0; p < _pattern_size; ++p)
                    at_t.push_back("~" + now(p, t));
                _after.injectivity.push_back(at_most_one_now(at_least(_pattern_size - 1, at_t), pairs_for_value(t),
                    [&](int) { return _before.injectivity[t]; }));
            }
            for (auto & implications : _before.implications) {
                auto & after = _after.implications.emplace_back(implications);
                for (int t = 0; t < _target_size; ++t)
                    if (! implications.rows[t].empty())
                        after.rows[t] = clause_now({{implications.p, t}}, pairs_for_permitted(implications, t), [&](int i) {
                            return _before.implications[implications_between(implications.kind, _moved[i][implications.p], _moved[i][implications.q])].rows[t];
                        });
            }
        }

        auto vertex_is_lowest_now() -> void
        {
            // member i is lowest, at t, if and only if we are in class i and the vertex is now at t
            _lowest_at_implies.assign(_classes, vector<long>(_target_size));
            _lowest_at_if.assign(_classes, vector<long>(_target_size));
            for (int i = 0; i < _classes; ++i)
                for (int t = 0; t < _target_size; ++t) {
                    auto a = pair_number(_vertex, t);
                    _lowest_at_implies[i][t] = rup("2 ~" + lowest_at(i, t) + " 1 " + _index[i] + " 1 " + now(_vertex, t) + " >= 2",
                        Cite{}.add(_index_definitions[i].backward).add(_lowest_at[i][t].forward).add(_both[i][a].backward).add(_both_implies[i][a]));
                    Cite hints;
                    hints.add(_both_if[i][a]).add(_both[i][a].forward).add(_before.at_most_one_value[_members[i]]);
                    for (int u = 0; u < _target_size; ++u)
                        if (u != t)
                            hints.add(_lowest_at[i][u].forward);
                    hints.add(_index_definitions[i].forward);
                    _lowest_at_if[i][t] = rup(Literals{"~" + _index[i], "~" + now(_vertex, t), lowest_at(i, t)}, hints);
                }

            // if any member is now at t, then something is below t + 1, by member and then t
            vector<vector<long>> something_below(_classes, vector<long>(_target_size, 0));
            for (int m = 0; m < _classes; ++m)
                for (int t = 0; t + 1 < _target_size; ++t) {
                    auto a = pair_number(_members[m], t);
                    vector<long> by_class;
                    for (int i = 0; i < _classes; ++i)
                        by_class.push_back(rup(Literals{"~" + _index[i], "~" + now(_members[m], t), "~" + none_below(t + 1)},
                            Cite{}.add(_both_if[i][a]).add(_both[i][a].forward).add(_none_below[t + 1].forward)));
                    something_below[m][t] = rup(Literals{"~" + now(_members[m], t), "~" + none_below(t + 1)}, Cite{}.add(by_class).add(_some_class));
                    forget(by_class);
                }

            auto at_least_one = _after.at_least_one_value[_vertex], at_most_one = _after.at_most_one_value[_vertex];
            _some_from.assign(_target_size, 0);
            _none_below_if.assign(_target_size, 0);
            _not_below.assign(_target_size, 0);
            for (int t = 1; t < _target_size; ++t) {
                vector<long> by_value;
                string sum;
                for (int u = t; u < _target_size; ++u) {
                    Cite hints;
                    for (int v = t + 1; v <= u; ++v)
                        hints.add(_none_below[v].forward);
                    for (int i = 0; i < _classes; ++i)
                        hints.add(_lowest_at_if[i][u]).add(_lowest_at[i][u].forward);
                    hints.add(_some_class);
                    by_value.push_back(rup(Literals{none_below(t), "~" + now(_vertex, u)}, hints));
                    sum += (u == t ? "" : " ") + to_string(by_value.back()) + (u == t ? "" : " +");
                }
                _none_below_if[t] = pol(sum);
                forget(by_value);

                Literals literals{"~" + none_below(t)};
                for (int u = t; u < _target_size; ++u)
                    literals.push_back(now(_vertex, u));
                Cite hints;
                for (int u = t; u > 1; --u)
                    hints.add(_none_below[u].forward);
                for (int u = 0; u < t; ++u)
                    hints.add(something_below[0][u]);
                _some_from[t] = rup(literals, hints.add(at_least_one));
                _not_below[t] = pol(to_string(_some_from[t]) + " " + at_most_one + " +");
            }

            // so any other member is above it
            _below_if.assign(_classes, vector<long>(_target_size, 0));
            for (int m = 1; m < _classes; ++m) {
                MappingConstraints::Implications member_implies{int(_members[m]), int(_vertex), _lowest.below_kind, vector<string>(_target_size), _lowest.below};
                for (int t = 0; t < _target_size; ++t) {
                    Literals literals{"~" + now(_members[m], t)};
                    for (int u = 0; u < t; ++u)
                        literals.push_back(now(_vertex, u));
                    Cite hints;
                    if (t + 1 < _target_size)
                        hints.add(something_below[m][t]).add(_none_below_if[t + 1]);
                    _below_if[m][t] = rup(literals, hints.add(_after.injectivity[t]).add(at_least_one));
                    member_implies.rows[t] = to_string(_below_if[m][t]);
                }
                to_core(_below_if[m]);

                MappingConstraints::Implications vertex_implies{int(_vertex), int(_members[m]), _lowest.above_kind, vector<string>(_target_size), _lowest.above};
                for (int t = 0; t < _target_size; ++t) {
                    Literals literals{"~" + now(_vertex, t)};
                    for (int u = t + 1; u < _target_size; ++u)
                        literals.push_back(now(_members[m], u));
                    Cite hints;
                    hints.add(at_most_one);
                    for (int u = 0; u <= t; ++u)
                        hints.add(_below_if[m][u]);
                    auto line = rup(literals, hints.add(_after.at_least_one_value[_members[m]]));
                    to_core({line});
                    vertex_implies.rows[t] = to_string(line);
                }
                _after.implications.push_back(member_implies);
                _after.implications.push_back(vertex_implies);
            }

            for (int i = 0; i < _classes; ++i) {
                to_core(_lowest_at_implies[i]);
                to_core(_lowest_at_if[i]);
            }
            to_core(_some_from);
            to_core(_none_below_if);
            to_core(_not_below);
            for (auto & by_value : something_below)
                for (auto & l : by_value)
                    if (l)
                        forget({l});
        }

        auto change_preserved_set() -> void
        {
            for (int p = 0; p < _pattern_size; ++p)
                for (int t = 0; t < _target_size; ++t) {
                    auto literals = ways(p, t);
                    Cite hints;
                    for (int i = 0; i < _classes; ++i)
                        hints.add(_both[i][pair_number(_moved_back[i][p], t)].backward);
                    hints.add(_some_class);
                    literals.push_back("~" + old(p, t));
                    _old_implies.push_back(rup(literals, hints));

                    string sum;
                    for (int i = 0; i < _classes; ++i)
                        sum += (i ? " " : "") + to_string(_both[i][pair_number(_moved_back[i][p], t)].forward) + " " + _index[i] + " w s" + (i ? " +" : "");
                    _old_if.push_back(pol(sum));
                }
            to_core(_old_implies);
            to_core(_old_if);

            for (int p = 0; p < _pattern_size; ++p)
                for (int t = 0; t < _target_size; ++t)
                    _proof.emit_proof_directive("preserved_rm " + old(p, t) + " : " + clause(ways(p, t)) + " ;");
            for (int i = 0; i < _classes; ++i)
                for (int p = 0; p < _pattern_size; ++p)
                    for (int t = 0; t < _target_size; ++t)
                        _proof.emit_proof_directive("preserved_rm " + both(i, p, t) + " : " + at_least(2, {_index[i], now(p, t)}) + " ;");
            for (int i = 0; i < _classes; ++i)
                for (int t = 0; t < _target_size; ++t)
                    _proof.emit_proof_directive("preserved_rm " + lowest_at(i, t) + " : " + at_least(2, {_index[i], now(_vertex, t)}) + " ;");
            for (int t = 1; t < _target_size; ++t) {
                Literals from_t;
                for (int u = t; u < _target_size; ++u)
                    from_t.push_back(now(_vertex, u));
                _proof.emit_proof_directive("preserved_rm " + none_below(t) + " : " + clause(from_t) + " ;");
            }
        }

        // Each old constraint follows from the new ones, because in each class, it is one of them.
        auto delete_at_most_one(const string & row, const vector<pair<int, int>> & over, const function<auto(int)->string> & image) -> void
        {
            delete_checked(row, [&](long negated) {
                Cite not_in;
                for (int i = 0; i < _classes; ++i) {
                    auto sum = image(i);
                    for (auto & [p, t] : over) {
                        auto a = pair_number(_moved_back[i][p], t);
                        sum += " " + to_string(_both[i][a].backward) + " + " + to_string(_both_implies[i][a]) + " " + _index[i] + " w s +";
                    }
                    not_in.add(pol(sum + " " + to_string(negated) + " + s"));
                }
                _proof.emit_proof_line("rup >= 1 : " + to_string(_some_class) + not_in.text() + " ;");
            });
        }

        auto delete_clause(const string & row, const vector<pair<int, int>> & if_these, const vector<pair<int, int>> & then_one_of,
            const function<auto(int)->string> & image) -> void
        {
            delete_checked(row, [&](long negated) {
                Cite not_in;
                for (int i = 0; i < _classes; ++i) {
                    Cite hints;
                    hints.add(negated);
                    for (auto & [p, t] : if_these) {
                        auto a = pair_number(_moved_back[i][p], t);
                        hints.add(_both[i][a].backward).add(_both_implies[i][a]);
                    }
                    for (auto & [p, t] : then_one_of)
                        hints.add(_old_if[pair_number(p, t)]).add(_both_if[i][pair_number(_moved_back[i][p], t)]);
                    hints.add(image(i));
                    not_in.add(rup(Literals{"~" + _index[i]}, hints));
                }
                _proof.emit_proof_line("rup >= 1 : " + to_string(_some_class) + not_in.text() + " ;");
            });
        }

        auto delete_old_constraints() -> void
        {
            for (int p = 0; p < _pattern_size; ++p) {
                auto over = pairs_for_vertex(p);
                delete_clause(_before.at_least_one_value[p], {}, over, [&](int i) { return _after.at_least_one_value[_moved_back[i][p]]; });
                delete_at_most_one(_before.at_most_one_value[p], over, [&](int i) { return _after.at_most_one_value[_moved_back[i][p]]; });
            }
            for (int t = 0; t < _target_size; ++t)
                delete_at_most_one(_before.injectivity[t], pairs_for_value(t), [&](int) { return _after.injectivity[t]; });
            for (auto & implications : _before.implications)
                for (int t = 0; t < _target_size; ++t)
                    if (! implications.rows[t].empty())
                        delete_clause(implications.rows[t], {{implications.p, t}}, pairs_for_permitted(implications, t), [&](int i) {
                            return _after.implications[implications_between(implications.kind, _moved_back[i][implications.p], _moved_back[i][implications.q])].rows[t];
                        });
        }

        // If member m is at t, then in the class that says so either it is lowest, or the vertex is
        // now below t.
        auto cite_if_member_at(Cite & cite, int m, int t) const -> void
        {
            cite.add(_old_implies[pair_number(_members[m], t)]);
            for (int i = 0; i < _classes; ++i) {
                auto p = _moved_back[i][_members[m]];
                cite.add(_both_implies[i][pair_number(p, t)]);
                if (p != _vertex)
                    cite.add(_below_if[_member_number[p]][t]);
            }
        }

        auto delete_definitions() -> void
        {
            auto at_least_one = _after.at_least_one_value[_vertex];
            for (int i = 0; i < _classes; ++i) {
                delete_checked(_index_definitions[i].forward, Cite{}.add(_lowest_at_if[i]).add(at_least_one));
                delete_checked(_index_definitions[i].backward, Cite{}.add(_lowest_at_implies[i]));
            }
            for (int i = 0; i < _classes; ++i)
                for (int t = 0; t < _target_size; ++t) {
                    auto a = pair_number(_vertex, t);
                    Cite forward, backward;
                    forward.add(_lowest_at_implies[i][t]).add(_both_if[i][a]).add(_old_if[pair_number(_members[i], t)]);
                    if (t > 0) {
                        forward.add(_none_below_if[t]);
                        backward.add(_not_below[t]);
                    }
                    backward.add(_lowest_at_if[i][t]).add(_one_class);
                    cite_if_member_at(backward, i, t);
                    delete_checked(_lowest_at[i][t].forward, forward);
                    delete_checked(_lowest_at[i][t].backward, backward);
                }
            for (int t = 1; t < _target_size; ++t) {
                Cite forward, backward;
                forward.add(_not_below[t]);
                if (t > 1)
                    forward.add(_none_below_if[t - 1]);
                forward.add(_some_from[t]);
                for (int m = 0; m < _classes; ++m)
                    cite_if_member_at(forward, m, t - 1);
                delete_checked(_none_below[t].forward, forward);

                backward.add(_none_below_if[t]);
                if (t > 1)
                    backward.add(_not_below[t - 1]);
                backward.add(at_least_one);
                for (int i = 0; i < _classes; ++i)
                    backward.add(_old_if[pair_number(_members[i], t - 1)]).add(_both_if[i][pair_number(_vertex, t - 1)]);
                delete_checked(_none_below[t].backward, backward.add(_some_class));
            }

            for (int p = 0; p < _pattern_size; ++p)
                for (int t = 0; t < _target_size; ++t) {
                    auto at = [&](int i) { return pair_number(_moved_back[i][p], t); };
                    for (int i = 0; i < _classes; ++i) {
                        Cite hints;
                        hints.add(_one_class);
                        for (int j = 0; j < _classes; ++j)
                            if (j != i)
                                hints.add(_both_implies[j][at(j)]);
                        delete_checked(_both[i][at(i)].backward, hints.add(_old_implies[pair_number(p, t)]));
                    }
                    for (int i = 0; i < _classes; ++i)
                        delete_checked(_both[i][at(i)].forward, Cite{}.add(_both_implies[i][at(i)]).add(_old_if[pair_number(p, t)]));
                }
            for (int p = 0; p < _pattern_size; ++p)
                for (int t = 0; t < _target_size; ++t) {
                    auto a = pair_number(p, t);
                    Cite hints;
                    for (int i = 0; i < _classes; ++i)
                        hints.add(_both_if[i][a]);
                    delete_checked(_now_definitions[a].forward, hints.add(_some_class));
                }
            for (int p = 0; p < _pattern_size; ++p)
                for (int t = 0; t < _target_size; ++t) {
                    auto a = pair_number(p, t);
                    delete_checked(to_string(_now_definitions[a].backward), [&](long negated) {
                        auto sum = to_string(negated);
                        for (int i = 0; i < _classes; ++i)
                            sum += " " + to_string(_both_implies[i][a]) + " " + _index[i] + " w s +";
                        pol(sum);
                    });
                }

            // nothing else has the old variables now, and then nothing has the auxiliary ones
            for (int p = 0; p < _pattern_size; ++p)
                for (int t = 0; t < _target_size; ++t)
                    delete_with_witness(old(p, t), _old_implies[pair_number(p, t)], _old_if[pair_number(p, t)]);
            for (int i = 0; i < _classes; ++i)
                for (int p = 0; p < _pattern_size; ++p)
                    for (int t = 0; t < _target_size; ++t)
                        delete_with_witness(both(i, p, t), _both_implies[i][pair_number(p, t)], _both_if[i][pair_number(p, t)]);
            for (int i = 0; i < _classes; ++i)
                for (int t = 0; t < _target_size; ++t)
                    delete_with_witness(lowest_at(i, t), _lowest_at_implies[i][t], _lowest_at_if[i][t]);
            for (int t = 1; t < _target_size; ++t) {
                delete_checked(to_string(_not_below[t]), [&](long negated) {
                    pol(to_string(_some_from[t]) + " " + _after.at_most_one_value[_vertex] + " + " + to_string(negated) + " +");
                });
                delete_with_witness(none_below(t), _some_from[t], _none_below_if[t]);
            }
        }

    public:
        OrbitProof(Proof & proof, const MappingConstraints & before, const OrbitInChain & orbit, vector<vector<string>> new_variables,
            const vector<string> & index_variables, const LowestInOrbit & lowest, const string & unique) :
            _proof(proof),
            _before(before),
            _now(move(new_variables)),
            _index(index_variables),
            _lowest(lowest),
            _unique(unique),
            _classes(int(orbit.others.size()) + 1),
            _pattern_size(before.variables.size()),
            _target_size(before.variables.at(0).size()),
            _vertex(orbit.vertex)
        {
            Permutation identity;
            for (int p = 0; p < _pattern_size; ++p)
                identity.push_back(p);
            _members.push_back(orbit.vertex);
            _moved.push_back(identity);
            for (auto & [member, permutation] : orbit.others) {
                _members.push_back(member);
                _moved.push_back(permutation);
            }
            _member_number.assign(_pattern_size, -1);
            for (int i = 0; i < _classes; ++i) {
                _member_number[_members[i]] = i;
                auto & back = _moved_back.emplace_back(_pattern_size);
                for (int p = 0; p < _pattern_size; ++p)
                    back[_moved[i][p]] = p;
            }
            for (unsigned i = 0; i < before.implications.size(); ++i)
                _implications_by_ends.emplace(tuple{before.implications[i].kind, before.implications[i].p, before.implications[i].q}, i);
        }

        auto prove() -> MappingConstraints
        {
            _proof.emit_proof_directive("% the lowest in the orbit of pattern vertex " + to_string(_vertex) + ", of " + to_string(_classes));
            define();
            _proof.emit_proof_directive("% exactly one member of the orbit is lowest");
            exactly_one_class();
            _proof.emit_proof_directive("% the constraints hold of the new variables: this needs the automorphisms to be automorphisms");
            classes_choose_what_is_now();
            constraints_hold_now();
            _proof.emit_proof_directive("% the vertex itself is now lowest");
            vertex_is_lowest_now();
            _proof.emit_proof_directive("% the old variables are a function of the new ones and the index");
            change_preserved_set();
            _proof.emit_proof_directive("% the old constraints follow from the new ones");
            delete_old_constraints();
            delete_definitions();
            return move(_after);
        }
    };
}

auto gss::innards::prove_lowest_in_orbit(Proof & proof, const MappingConstraints & before, const OrbitInChain & orbit,
    vector<vector<string>> new_variables, const vector<string> & index_variables, const LowestInOrbit & lowest, const string & unique) -> MappingConstraints
{
    return OrbitProof{proof, before, orbit, move(new_variables), index_variables, lowest, unique}.prove();
}
