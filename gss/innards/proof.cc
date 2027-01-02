#include <gss/innards/proof.hh>
#include <gss/innards/refutation_order.hh>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <sstream>
#include <tuple>
#include <unordered_map>
#include <utility>

using namespace gss;
using namespace gss::innards;

using std::copy;
using std::endl;
using std::find;
using std::function;
using std::istreambuf_iterator;
using std::make_unique;
using std::map;
using std::max;
using std::min;
using std::move;
using std::ofstream;
using std::optional;
using std::ostream;
using std::ostreambuf_iterator;
using std::pair;
using std::set;
using std::string;
using std::stringstream;
using std::to_string;
using std::tuple;
using std::unique_ptr;
using std::unordered_map;
using std::vector;

ProofError::ProofError(const string & m) noexcept :
    _message("Proof error: " + m)
{
}

auto ProofError::what() const noexcept -> const char *
{
    return _message.c_str();
}

struct Proof::Imp
{
    string opb_filename, log_filename;
    stringstream model_stream, model_prelude_stream;
    unique_ptr<ostream> proof_stream;
    bool super_extra_verbose = false;

    map<pair<long, long>, string> variable_mappings;
    map<long, string> binary_variable_mappings;
    map<tuple<long, long, long>, string> connected_variable_mappings;
    map<tuple<long, long, long, long>, string> connected_variable_mappings_aux;
    map<long, string> at_least_one_value_constraints, at_most_one_value_constraints, injectivity_constraints;
    map<pair<long, long>, string> non_edge_constraints;
    long objective_line = 0;
    stringstream objective_sum;

    unordered_map<string, string> cached_proof_lines;

    long nb_constraints = 0;
    long proof_line = 0;
    int largest_level_set = 0;
    int active_level = 0;

    // For counting / enumeration: solution-blocking constraints (and the backtrack
    // nogoods that justify deleting them) would otherwise accumulate, which is
    // exponentially expensive when there are many solutions. We move each backtrack
    // nogood into the core and, on backtracking out of a level, checked-delete the
    // blocking constraints and now-subsumed core nogoods recorded at that level.
    // Keyed by the proof level the line was created at.
    map<int, vector<long>> deletable_core_lines_by_level;

    bool clique_encoding = false;
    bool doing_mcs_by_clique = false;

    bool doing_hom_colour_proof = false;
    NamedVertex hom_colour_proof_p, hom_colour_proof_t;
    vector<NamedVertex> p_clique;
    map<int, NamedVertex> t_clique_neighbourhood;
    map<pair<pair<NamedVertex, NamedVertex>, pair<NamedVertex, NamedVertex>>, long> clique_for_hom_non_edge_constraints;

    vector<pair<int, int>> zero_in_proof_objectives;

    // set when the non-edge constraints are derived on demand rather than being in the model
    function<auto(int, int)->string> lazy_non_edge;

    // The assumption a component's search runs under, when the search splits (see
    // SplitProof).
    optional<string> split_assumption;

    // If images of what is refuted will be excluded, in which case proof_stream is a file of
    // steps, with this name, until the proof is finished.
    optional<RefutationOrder> refutation_order;
    string steps_filename;

    // Every label defined so far, in the model or the proof. VeriPB would let a later line
    // take over a label, silently changing what every later citation of it means, so we
    // never do that: a second definition is a bug, and throws.
    set<string> labels;

    auto define_label(const string & line) -> void
    {
        if (line.empty() || line[0] != '@')
            return;
        auto label = line.substr(0, line.find(' '));
        if (! labels.insert(label).second)
            throw ProofError{"the label " + label + " is defined twice"};
    }

    auto start_proof(ostream & out) -> void
    {
        out << "pseudo-Boolean proof version 3.0\n";
        out << "f " << nb_constraints << " ;\n";
    }

    // Nothing is written after this.
    auto finish_proof() -> void
    {
        if (! refutation_order)
            return;

        if (! proof_stream->flush())
            throw ProofError{"Error writing proof steps to '" + steps_filename + "'"};
        proof_stream = make_unique<ofstream>(log_filename);
        start_proof(*proof_stream);
        {
            std::ifstream steps{steps_filename};
            refutation_order->write_proof(steps, nb_constraints, *proof_stream);
            if (! steps.eof())
                throw ProofError{"Error reading proof steps from '" + steps_filename + "'"};
        }
        if (! proof_stream->flush())
            throw ProofError{"Error writing proof file to '" + log_filename + "'"};
        std::filesystem::remove(steps_filename);
    }
};

Proof::Proof(const ProofOptions & options) :
    _imp(make_unique<Imp>())
{
    _imp->opb_filename = options.opb_file;
    _imp->log_filename = options.log_file;
    _imp->super_extra_verbose = options.super_extra_verbose;
}

Proof::Proof(Proof &&) = default;

Proof::~Proof() = default;

auto Proof::operator=(Proof &&) -> Proof & = default;

auto Proof::create_cp_variable(int pattern_vertex, int target_size,
    const function<auto(int)->string> & pattern_name,
    const function<auto(int)->string> & target_name) -> void
{
    for (int i = 0; i < target_size; ++i)
        _imp->variable_mappings.emplace(pair{pattern_vertex, i}, pattern_name(pattern_vertex) + "_" + target_name(i));

    _imp->model_stream << "* vertex " << pattern_vertex << " domain\n";
    auto al1_label = "@al1" + pattern_name(pattern_vertex);
    _imp->define_label(al1_label);
    stringstream al1_constraint;
    al1_constraint << al1_label << " ";
    for (int i = 0; i < target_size; ++i)
        al1_constraint << "1 x" << _imp->variable_mappings[{pattern_vertex, i}] << " ";
    al1_constraint << ">= 1";
    _imp->model_stream << al1_constraint.str() << " ;\n";
    ++_imp->nb_constraints;
    _imp->at_least_one_value_constraints.emplace(pattern_vertex, al1_label);

    auto am1_label = "@am1" + pattern_name(pattern_vertex);
    _imp->define_label(am1_label);
    stringstream am1_constraint;
    am1_constraint << am1_label << " ";
    for (int i = 0; i < target_size; ++i)
        am1_constraint << "-1 x" << _imp->variable_mappings[{pattern_vertex, i}] << " ";
    am1_constraint << ">= -1";
    _imp->model_stream << am1_constraint.str() << " ;\n";
    ++_imp->nb_constraints;
    _imp->at_most_one_value_constraints.emplace(pattern_vertex, am1_label);
}

auto Proof::create_injectivity_constraints(int pattern_size, int target_size,
    const function<auto(int)->string> & target_name) -> void
{
    for (int v = 0; v < target_size; ++v) {
        _imp->model_stream << "* injectivity on value " << v << '\n';
        auto inj_label = "@inj" + target_name(v);
        _imp->define_label(inj_label);
        _imp->model_stream << inj_label << " ";

        for (int p = 0; p < pattern_size; ++p) {
            auto x = _imp->variable_mappings.find(pair{p, v});
            if (x != _imp->variable_mappings.end())
                _imp->model_stream << "-1 x" << x->second << " ";
        }
        _imp->model_stream << ">= -1 ;\n";
        ++_imp->nb_constraints;
        _imp->injectivity_constraints.emplace(v, inj_label);
    }
}

auto Proof::create_forbidden_assignment_constraint(int p, int t) -> void
{
    _imp->model_stream << "* forbidden assignment\n";
    _imp->model_stream << "1 ~x" << _imp->variable_mappings[pair{p, t}] << " >= 1 ;\n";
    ++_imp->nb_constraints;
}

auto Proof::start_adjacency_constraints_for(int p, int t) -> void
{
    _imp->model_stream << "* adjacency " << p << " maps to " << t << '\n';
}

auto Proof::create_adjacency_constraint(const NamedVertex & p, const NamedVertex & q, const NamedVertex & t,
    const vector<int> & uu, bool) -> void
{
    auto adj_label = "@adj" + p.second + "_" + t.second + "_" + q.second;
    _imp->define_label(adj_label);

    _imp->model_stream << adj_label << " ";
    _imp->model_stream << "1 ~x" << _imp->variable_mappings[pair{p.first, t.first}];
    for (auto & u : uu)
        _imp->model_stream << " 1 x" << _imp->variable_mappings[pair{q.first, u}];
    _imp->model_stream << " >= 1 ;\n";
    ++_imp->nb_constraints;
}

auto Proof::emit_preserved_assignment_variables() -> void
{
    // List exactly the assignment variables as the projected (preserved) set,
    // so VeriPB counts solutions in terms of the high-level mapping. The line
    // goes into the prelude, which finalise_model writes immediately after the
    // header and before any constraint.
    _imp->model_prelude_stream << "preserved:";
    for (auto & [_, name] : _imp->variable_mappings)
        _imp->model_prelude_stream << " x" << name;
    _imp->model_prelude_stream << " ;\n";
}

auto Proof::finalise_model() -> void
{
    unique_ptr<ostream> f = make_unique<ofstream>(_imp->opb_filename);

    *f << "* #variable= " << (_imp->variable_mappings.size() + _imp->binary_variable_mappings.size() + _imp->connected_variable_mappings.size() + _imp->connected_variable_mappings_aux.size())
       << " #constraint= " << _imp->nb_constraints << ";\n";
    copy(istreambuf_iterator<char>{_imp->model_prelude_stream}, istreambuf_iterator<char>{}, ostreambuf_iterator<char>{*f});
    _imp->model_prelude_stream.clear();
    copy(istreambuf_iterator<char>{_imp->model_stream}, istreambuf_iterator<char>{}, ostreambuf_iterator<char>{*f});
    _imp->model_stream.clear();

    if (! *f)
        throw ProofError{"Error writing opb file to '" + _imp->opb_filename + "'"};

    if (_imp->refutation_order) {
        _imp->steps_filename = _imp->log_filename + ".steps";
        _imp->proof_stream = make_unique<ofstream>(_imp->steps_filename);
    }
    else {
        _imp->proof_stream = make_unique<ofstream>(_imp->log_filename);
        _imp->start_proof(*_imp->proof_stream);
    }
    _imp->proof_line += _imp->nb_constraints;

    if (! *_imp->proof_stream)
        throw ProofError{"Error writing proof file to '" + (_imp->refutation_order ? _imp->steps_filename : _imp->log_filename) + "'"};
}

auto Proof::allow_images() -> void
{
    _imp->refutation_order.emplace();
}

auto Proof::refuted(const vector<pair<int, int>> & decisions) -> int
{
    vector<string> variables;
    for (auto & [var, val] : decisions)
        variables.push_back(_imp->variable_mappings.at(pair{var, val}));
    auto cube = _imp->refutation_order->add_cube(move(variables));
    at_level_zero([&] {
        for (auto & line : _imp->refutation_order->lines_for_refuted(cube))
            emit_proof_line(line);
    });
    return cube;
}

auto Proof::exclude_image(int refuted, const vector<pair<int, int>> & decisions,
    const vector<unsigned> * pattern_permutation, const vector<unsigned> * target_permutation) -> void
{
    string constraint, witness;
    for (auto & [var, val] : decisions)
        constraint += "1 ~x" + _imp->variable_mappings.at(pair{var, val}) + " ";
    for (auto & [vertices, name] : _imp->variable_mappings) {
        auto to = vertices;
        if (pattern_permutation)
            to.first = pattern_permutation->at(vertices.first);
        if (target_permutation)
            to.second = target_permutation->at(vertices.second);
        if (to != vertices)
            witness += "x" + name + " -> x" + _imp->variable_mappings.at(to) + " ";
    }
    emit_proof_line(_imp->refutation_order->line_for_image(refuted, constraint + ">= 1", witness));
}

auto Proof::finish_unsat_proof() -> void
{
    *_imp->proof_stream << "% asserting that we've proved unsat\n";
    *_imp->proof_stream << "rup >= 1 ;\n";
    ++_imp->proof_line;
    *_imp->proof_stream << "output NONE;\n"
                        << "conclusion UNSAT : -1;\n"
                        << "end pseudo-Boolean proof;\n";
    _imp->finish_proof();
}

auto Proof::finish_sat_proof() -> void
{
    *_imp->proof_stream << "output NONE;\n"
                        << "conclusion SAT;\n"
                        << "end pseudo-Boolean proof;\n";
    _imp->finish_proof();
}

auto Proof::finish_enumeration_proof(const loooong & number_of_solutions, bool complete) -> void
{
    if (complete) {
        // Every solution has been logged with solx and excluded, so the
        // remaining problem is unsatisfiable: assert the contradiction and
        // conclude a complete enumeration of exactly this many solutions.
        *_imp->proof_stream << "% asserting that we've enumerated every solution\n";
        *_imp->proof_stream << "rup >= 1 ;\n";
        ++_imp->proof_line;
        *_imp->proof_stream << "output NONE;\n"
                            << "conclusion ENUMERATION_COMPLETE " << number_of_solutions << " : -1;\n"
                            << "end pseudo-Boolean proof;\n";
        _imp->finish_proof();
    }
    else {
        // We stopped early (timeout or solution limit): we have witnessed this
        // many solutions but make no claim that there are no others.
        *_imp->proof_stream << "output NONE;\n"
                            << "conclusion ENUMERATION_PARTIAL " << number_of_solutions << ";\n"
                            << "end pseudo-Boolean proof;\n";
        _imp->finish_proof();
    }
}

auto Proof::finish_unknown_proof() -> void
{
    *_imp->proof_stream << "output NONE;\n"
                        << "conclusion NONE;\n"
                        << "end pseudo-Boolean proof;\n";
    _imp->finish_proof();
}

auto Proof::finish_optimisation_proof(int size) -> void
{
    *_imp->proof_stream << "rup" << _imp->objective_sum.str() << " >= " << size << ";\n";
    *_imp->proof_stream << "output NONE;\n"
                        << "conclusion BOUNDS " << size << " " << size << ";\n"
                        << "end pseudo-Boolean proof;\n";
    _imp->finish_proof();
}

auto Proof::root_propagation_failed() -> void
{
    *_imp->proof_stream << "% root node propagation failed\n";
}

auto Proof::guessing(int depth, const NamedVertex & branch_v, const NamedVertex & val) -> void
{
    *_imp->proof_stream << "% [" << depth << "] guessing " << branch_v.second << "=" << val.second << '\n';
}

auto Proof::incorrect_guess(const vector<pair<int, int>> & decisions, bool failure) -> void
{
    if (failure)
        *_imp->proof_stream << "% [" << decisions.size() << "] incorrect guess\n";
    else
        *_imp->proof_stream << "% [" << decisions.size() << "] backtracking\n";

    *_imp->proof_stream << "rup";
    for (auto & [var, val] : decisions)
        *_imp->proof_stream << " 1 ~x" << _imp->variable_mappings[pair{var, val}];
    *_imp->proof_stream << " >= 1 ;\n";
    ++_imp->proof_line;

    if (_imp->refutation_order)
        return;

    // this backtrack nogood justifies deleting the blocking constraints (and deeper,
    // now-subsumed, nogoods) below it, so it has to live in the core; it is itself
    // deleted when we backtrack past its level
    *_imp->proof_stream << "core id " << _imp->proof_line << " ;\n";
    _imp->deletable_core_lines_by_level[_imp->active_level].push_back(_imp->proof_line);
}

auto Proof::out_of_guesses(const vector<pair<int, int>> &) -> void
{
}

auto Proof::start_level(int l) -> void
{
    *_imp->proof_stream << "setlvl " << l << ";\n";
    _imp->largest_level_set = max(_imp->largest_level_set, l);
    _imp->active_level = l;
}

auto Proof::back_up_to_level(int l) -> void
{
    *_imp->proof_stream << "setlvl " << l << ";\n";
    _imp->largest_level_set = max(_imp->largest_level_set, l);
    _imp->active_level = l;
}

auto Proof::wipe_level(int l) -> void
{
    // the wipe removes every constraint tagged at a level >= l, so anything we were
    // holding for a later checked deletion at those levels is gone: forget it, or the
    // `del id` we would emit later names an already-deleted constraint.
    erase_if(_imp->deletable_core_lines_by_level, [&](const auto & e) { return e.first >= l; });

    *_imp->proof_stream << "wiplvl " << l << ";\n";
}

auto Proof::forget_level(int l) -> void
{
    // checked-delete the blocking constraints and core nogoods recorded at this
    // level or deeper: the backtrack nogood just emitted (one level up, now in the
    // core) subsumes them, so each deletion re-derives by RUP. This is what keeps
    // a counting proof linear in the search depth rather than the solution count.
    for (auto it = _imp->deletable_core_lines_by_level.begin(); it != _imp->deletable_core_lines_by_level.end();) {
        if (it->first >= l) {
            for (auto & id : it->second)
                *_imp->proof_stream << "del id " << id << " ;\n";
            it = _imp->deletable_core_lines_by_level.erase(it);
        }
        else
            ++it;
    }

    if (_imp->largest_level_set >= l)
        wipe_level(l);
}

auto Proof::back_up_to_top() -> void
{
    // A restart abandons the whole search tree rather than backtracking out of it level
    // by level, so the per-level deletion bookkeeping never gets its matching
    // forget_level calls. What it still holds are the core lines on the current branch:
    // the backtrack nogoods, and when counting, the blocking constraints of solutions
    // whose level has not been backtracked out of. A backtrack nogood is in the core but
    // tagged at a search level, so the next wiplvl at or above that level would delete
    // it, and wiping a core constraint is an unchecked deletion, after which VeriPB
    // refuses any solx (#106). So move each one to level 0 instead: copy it there, put
    // the copy in the core, and then checked-delete the original, which the copy
    // trivially implies. (A blocking constraint is at level 0 already, so for it this
    // only swaps one copy for another.) The copies are valid nogoods, and blocking
    // constraints must stay for the restarted search anyway, so keeping them for the
    // rest of the proof costs only their size.
    *_imp->proof_stream << "setlvl " << 0 << ";\n";
    _imp->active_level = 0;

    for (auto & [_, ids] : _imp->deletable_core_lines_by_level)
        for (auto & id : ids) {
            *_imp->proof_stream << "pol " << id << " ;\n";
            ++_imp->proof_line;
            *_imp->proof_stream << "core id " << _imp->proof_line << " ;\n";
            *_imp->proof_stream << "del id " << id << " ;\n";
        }

    _imp->deletable_core_lines_by_level.clear();
}

auto Proof::post_restart_nogood(const vector<pair<int, int>> & decisions) -> void
{
    *_imp->proof_stream << "% [" << decisions.size() << "] restart nogood\n";
    *_imp->proof_stream << "rup";
    for (auto & [var, val] : decisions)
        *_imp->proof_stream << " 1 ~x" << _imp->variable_mappings[pair{var, val}];
    *_imp->proof_stream << " >= 1 ;\n";
    ++_imp->proof_line;
}

auto Proof::post_solution(const vector<pair<NamedVertex, NamedVertex>> & decisions) -> void
{
    *_imp->proof_stream << "% found solution";
    for (auto & [var, val] : decisions)
        *_imp->proof_stream << " " << var.second << "=" << val.second;
    *_imp->proof_stream << ";\n";

    if (_imp->refutation_order) {
        // Only the fact that there is a solution matters, and excluding it needs a preserved
        // set, which a witness that permutes the variables cannot have. This adds no constraint.
        *_imp->proof_stream << "sol";
        for (auto & [var, val] : decisions)
            *_imp->proof_stream << " x" << _imp->variable_mappings[pair{var.first, val.first}];
        *_imp->proof_stream << ";\n";
        return;
    }

    // Emit the solution-excluding (solx) rule at the top proof level. The
    // blocking constraint it introduces must persist for the rest of the proof
    // (so the solution count stays sound); if we logged it at the current deep
    // search level, the wiplvl that cleans up this subtree on backtrack would
    // delete it, weakening the guarantee.
    if (0 != _imp->active_level)
        *_imp->proof_stream << "setlvl 0;\n";

    *_imp->proof_stream << "solx";
    for (auto & [var, val] : decisions)
        *_imp->proof_stream << " x" << _imp->variable_mappings[pair{var.first, val.first}];
    *_imp->proof_stream << ";\n";
    ++_imp->proof_line;

    // remember to checked-delete this blocking constraint once we backtrack out
    // of the level it was found at (it is then subsumed by a backtrack nogood)
    _imp->deletable_core_lines_by_level[_imp->active_level].push_back(_imp->proof_line);

    if (0 != _imp->active_level)
        *_imp->proof_stream << "setlvl " << _imp->active_level << ";\n";
}

auto Proof::post_solution(const vector<int> & solution) -> void
{
    *_imp->proof_stream << "solx";
    for (auto & v : solution)
        *_imp->proof_stream << " x" << _imp->binary_variable_mappings[v];
    *_imp->proof_stream << ";\n";
    ++_imp->proof_line;
}

auto Proof::new_incumbent(const vector<pair<int, bool>> & solution) -> void
{
    *_imp->proof_stream << "soli";
    for (auto & [v, t] : solution)
        *_imp->proof_stream << " " << (t ? "" : "~") << "x" << _imp->binary_variable_mappings[v];
    for (auto & [v, w] : _imp->zero_in_proof_objectives)
        *_imp->proof_stream << " ~"
                            << "x" << _imp->variable_mappings[pair{v, w}];
    *_imp->proof_stream << ";\n";
    _imp->objective_line = ++_imp->proof_line;
}

auto Proof::new_incumbent(const vector<tuple<NamedVertex, NamedVertex, bool>> & decisions) -> void
{
    *_imp->proof_stream << "soli";
    for (auto & [var, val, t] : decisions)
        *_imp->proof_stream << " " << (t ? "" : "~") << "x" << _imp->variable_mappings[pair{var.first, val.first}];
    *_imp->proof_stream << ";\n";
    _imp->objective_line = ++_imp->proof_line;
}

auto Proof::emit_proof_line(const string & line) -> long
{
    _imp->define_label(line);
    *_imp->proof_stream << line << "\n";
    return ++_imp->proof_line;
}

auto Proof::emit_proof_directive(const string & line) -> void
{
    *_imp->proof_stream << line << "\n";
}

auto Proof::current_proof_line() const -> long
{
    return _imp->proof_line;
}

auto Proof::active_level() const -> int
{
    return _imp->active_level;
}

auto Proof::variable_name(int p, int t) const -> const string &
{
    return _imp->variable_mappings.at(pair<long, long>{p, t});
}

auto Proof::at_least_one_value_labels() const -> const map<long, string> &
{
    return _imp->at_least_one_value_constraints;
}

auto Proof::injectivity_labels() const -> const map<long, string> &
{
    return _imp->injectivity_constraints;
}

auto Proof::emit_model_constraint(const string & line) -> void
{
    _imp->define_label(line);
    _imp->model_stream << line << "\n";
    ++_imp->nb_constraints;
}

auto Proof::emit_model_comment(const string & line) -> void
{
    _imp->model_stream << line << "\n";
}

auto Proof::injectivity_label(int t) const -> const string &
{
    return _imp->injectivity_constraints.at(t);
}

auto Proof::at_most_one_value_label(int p) const -> const string &
{
    return _imp->at_most_one_value_constraints.at(p);
}

auto Proof::at_least_one_value_label(int p) const -> const string &
{
    return _imp->at_least_one_value_constraints.at(p);
}

auto Proof::cached_proof_line(const string & key) const -> optional<string>
{
    auto it = _imp->cached_proof_lines.find(key);
    if (it == _imp->cached_proof_lines.end())
        return {};
    return it->second;
}

auto Proof::cache_proof_line(const string & key, const string & label) -> void
{
    _imp->cached_proof_lines.emplace(key, label);
}

auto Proof::create_binary_variable(int vertex,
    const function<auto(int)->string> & name) -> void
{
    _imp->binary_variable_mappings.emplace(vertex, name(vertex));
}

auto Proof::create_objective(int n, optional<int> d) -> void
{
    if (d) {
        _imp->model_stream << "* objective\n";
        for (int v = 0; v < n; ++v)
            _imp->model_stream << "1 x" << _imp->binary_variable_mappings[v] << " ";
        _imp->model_stream << ">= " << *d << ";\n";
        _imp->objective_line = ++_imp->nb_constraints;
    }
    else {
        _imp->model_prelude_stream << "min:";
        for (int v = 0; v < n; ++v)
            _imp->model_prelude_stream << " 1 ~x" << _imp->binary_variable_mappings[v];
        _imp->model_prelude_stream << " ;\n";

        for (int v = 0; v < n; ++v)
            _imp->objective_sum << " 1 ~x" << _imp->binary_variable_mappings[v];
    }
}

auto Proof::create_non_edge_constraint(const NamedVertex & p, const NamedVertex & q) -> void
{
    auto name = string{"@noedge"} + (p.first < q.first ? p.second : q.second) + "_" + (p.first < q.first ? q.second : p.second);
    _imp->define_label(name);

    _imp->model_stream << name << " -1 x" << _imp->binary_variable_mappings[p.first] << " -1 x" << _imp->binary_variable_mappings[q.first] << " >= -1 ;\n";

    ++_imp->nb_constraints;
    _imp->non_edge_constraints.emplace(pair{p.first, q.first}, name);
    _imp->non_edge_constraints.emplace(pair{q.first, p.first}, name);
}

auto Proof::create_null_decision_bound(int p, int t, optional<int> d) -> void
{
    if (d) {
        _imp->model_stream << "* objective\n";
        for (int v = 0; v < p; ++v)
            _imp->model_stream << " 1 x" << _imp->variable_mappings[pair{v, t}] << " ";
        _imp->model_stream << ">= " << *d << " ;\n";
        _imp->objective_line = ++_imp->nb_constraints;
    }
    else {
        _imp->model_prelude_stream << "min:";
        for (int v = 0; v < p; ++v)
            _imp->model_prelude_stream << " 1 x" << _imp->variable_mappings[pair{v, t}] << " ";
        _imp->model_prelude_stream << " ;\n";

        for (int v = 0; v < p; ++v)
            _imp->objective_sum << " 1 x" << _imp->variable_mappings[pair{v, t}] << " ";
    }
}

auto Proof::backtrack_from_binary_variables(const vector<int> & v) -> void
{
    if (! _imp->doing_hom_colour_proof) {
        *_imp->proof_stream << "rup";
        for (auto & w : v)
            *_imp->proof_stream << " 1 ~x" << _imp->binary_variable_mappings[w];
        *_imp->proof_stream << " >= 1 ;\n";
        ++_imp->proof_line;
    }
    else {
        *_imp->proof_stream << "% backtrack shenanigans, depth " << v.size() << '\n';
        function<auto(unsigned, const vector<pair<int, int>> &)->void> f;
        f = [&](unsigned d, const vector<pair<int, int>> & trail) -> void {
            if (d == v.size()) {
                *_imp->proof_stream << "rup 1 ~x" << _imp->variable_mappings[pair{_imp->hom_colour_proof_p.first, _imp->hom_colour_proof_t.first}];
                for (auto & t : trail)
                    *_imp->proof_stream << " 1 ~x" << _imp->variable_mappings[t];
                *_imp->proof_stream << " >= 1 ;\n";
                ++_imp->proof_line;
            }
            else {
                for (auto & p : _imp->p_clique) {
                    vector<pair<int, int>> new_trail{trail};
                    new_trail.emplace_back(pair{p.first, _imp->t_clique_neighbourhood.find(v[d])->second.first});
                    f(d + 1, new_trail);
                }
            }
        };
        f(0, {});
    }
}

auto Proof::colour_bound(const vector<vector<int>> & ccs, const vector<CliqueConflict> & conflicts) -> void
{
    if (conflicts.empty()) {
        colour_bound(ccs);
        return;
    }

    if (_imp->lazy_non_edge) {
        vector<pair<int, int>> needed;
        auto all_pairs = [&](const vector<int> & s) {
            for (unsigned i = 0; i < s.size(); ++i)
                for (unsigned j = 0; j < i; ++j)
                    needed.emplace_back(s[i], s[j]);
        };
        for (auto & cc : ccs)
            all_pairs(cc);
        for (auto & cf : conflicts) {
            all_pairs(cf.independent_set);
            all_pairs(cf.class1);
            all_pairs(cf.class2);
            for (auto & u : cf.non_neighbours)
                needed.emplace_back(cf.filtered_vertex, u);
        }
        ensure_non_edges(needed);
    }

    // "at most one of s", as a reverse polish subexpression. A single vertex needs no
    // derivation at all, just the literal axiom saying its variable is at most one; a
    // pair is exactly the non-edge constraint; anything longer is built up a vertex at a
    // time, multiplying what we have by i and dividing by i + 1 once the i new non-edges
    // are added. This is what do_one_cc in the plain colour bound does, factored out
    // because a conflict needs it three times over.
    auto at_most_one = [&](const vector<int> & s) -> string {
        stringstream r;
        if (1 == s.size())
            r << "~x" << _imp->binary_variable_mappings[s[0]];
        else {
            r << _imp->non_edge_constraints.at(pair{s[0], s[1]});
            for (unsigned i = 2; i < s.size(); ++i) {
                r << " " << i << " *";
                for (unsigned j = 0; j < i; ++j)
                    r << " " << _imp->non_edge_constraints.at(pair{s[i], s[j]}) << " +";
                r << " " << (i + 1) << " d";
            }
        }
        return r.str();
    };

    // "at most two of class1 u class2 u {v}", for an inconsistent triple.
    //
    // Taking v costs a whole unit of the bound on the two classes: the non-edges from v
    // knock out everything in them it is not adjacent to, and what remains is an
    // independent set precisely because no vertex of class2 is adjacent to both v and
    // the one vertex of class1 that v can see. Adding nbar - 1 copies of the plain
    // two-class bound only makes every coefficient nbar so that the division is legal;
    // the right hand side lands one short of 3 * nbar, and the rounding does the rest.
    auto conflict = [&](const CliqueConflict & cf) -> string {
        stringstream r;
        auto within_neighbourhood = at_most_one(cf.independent_set);

        if (cf.non_neighbours.empty()) {
            // v sees all of both classes, so the independent set is the whole of them
            // and all that is left to account for is v itself
            r << within_neighbourhood << " ~x" << _imp->binary_variable_mappings[cf.filtered_vertex] << " +";
        }
        else {
            bool first = true;
            for (auto & u : cf.non_neighbours) {
                r << " " << _imp->non_edge_constraints.at(pair{cf.filtered_vertex, u});
                if (! first)
                    r << " +";
                first = false;
            }
            r << " " << within_neighbourhood << " +";
            if (cf.non_neighbours.size() > 1)
                r << " " << at_most_one(cf.class1) << " " << at_most_one(cf.class2) << " + "
                  << (cf.non_neighbours.size() - 1) << " * + " << cf.non_neighbours.size() << " d";
        }
        return r.str();
    };

    *_imp->proof_stream << "% bound, " << conflicts.size() << " inconsistent triple(s), ccs";
    for (auto & cc : ccs) {
        *_imp->proof_stream << " [";
        for (auto & c : cc)
            *_imp->proof_stream << " " << c;
        *_imp->proof_stream << " ]";
    }
    for (auto & cf : conflicts) {
        *_imp->proof_stream << " conflict [ " << cf.filtered_vertex << " |";
        for (auto & c : cf.class1)
            *_imp->proof_stream << " " << c;
        *_imp->proof_stream << " |";
        for (auto & c : cf.class2)
            *_imp->proof_stream << " " << c;
        *_imp->proof_stream << " ]";
    }
    *_imp->proof_stream << '\n';

    auto how_many_summands = 0u;
    *_imp->proof_stream << "pol ";

    for (auto & cc : ccs)
        if (cc.size() > 1) {
            *_imp->proof_stream << " " << at_most_one(cc);
            ++how_many_summands;
        }

    for (auto & cf : conflicts) {
        *_imp->proof_stream << " " << conflict(cf);
        ++how_many_summands;
    }

    *_imp->proof_stream << " " << _imp->objective_line;
    for (unsigned n = 0; n < how_many_summands; ++n)
        *_imp->proof_stream << " +";
    *_imp->proof_stream << ";\n";
    ++_imp->proof_line;
}

auto Proof::colour_bound(const vector<vector<int>> & ccs) -> void
{
    if (_imp->lazy_non_edge && ! _imp->doing_hom_colour_proof) {
        vector<pair<int, int>> needed;
        for (auto & cc : ccs)
            for (unsigned i = 0; i < cc.size(); ++i)
                for (unsigned j = 0; j < i; ++j)
                    needed.emplace_back(cc[i], cc[j]);
        ensure_non_edges(needed);
    }

    *_imp->proof_stream << "% bound, ccs";
    for (auto & cc : ccs) {
        *_imp->proof_stream << " [";
        for (auto & c : cc)
            *_imp->proof_stream << " " << c;
        *_imp->proof_stream << " ]";
    }
    *_imp->proof_stream << '\n';

    auto how_many_summands = 0u;
    auto do_one_cc = [&](const auto & cc, const auto & non_edge_constraint) {
        if (cc.size() > 2) {
            *_imp->proof_stream << " " << non_edge_constraint(cc[0], cc[1]);

            for (unsigned i = 2; i < cc.size(); ++i) {
                *_imp->proof_stream << " " << i << " *";
                for (unsigned j = 0; j < i; ++j)
                    *_imp->proof_stream << " " << non_edge_constraint(cc[i], cc[j]) << " +";
                *_imp->proof_stream << " " << (i + 1) << " d";
            }

            ++how_many_summands;
        }
        else if (cc.size() == 2) {
            *_imp->proof_stream << " " << non_edge_constraint(cc[0], cc[1]);
            ++how_many_summands;
        }
    };

    *_imp->proof_stream << "pol ";

    for (auto & cc : ccs) {
        // A singleton colour class is a single 0/1 variable in the clique solver's own model,
        // so it contributes at most one for free. In the homomorphism clique proof it is the sum
        // of x_q_c over the pattern clique, and its at-most-one still has to be derived (#143).
        if (cc.size() == 1 && ! _imp->doing_hom_colour_proof)
            continue;

        if (_imp->doing_hom_colour_proof) {
            vector<pair<NamedVertex, NamedVertex>> bigger_cc;
            for (auto & c : cc)
                for (auto & v : _imp->p_clique)
                    bigger_cc.push_back(pair{v, _imp->t_clique_neighbourhood.find(c)->second});

            do_one_cc(bigger_cc, [&](const pair<NamedVertex, NamedVertex> & a, const pair<NamedVertex, NamedVertex> & b) -> long {
                return _imp->clique_for_hom_non_edge_constraints[pair{a, b}];
            });
        }
        else
            do_one_cc(cc, [&](int a, int b) -> string { return _imp->non_edge_constraints.at(pair{a, b}); });
    }

    *_imp->proof_stream << " " << _imp->objective_line;
    for (unsigned n = 0; n < how_many_summands; ++n)
        *_imp->proof_stream << " +";
    *_imp->proof_stream << ";\n";
    ++_imp->proof_line;
}

auto Proof::prepare_hom_clique_proof(const NamedVertex & p, const NamedVertex & t, unsigned size) -> void
{
    *_imp->proof_stream << "% clique of size " << size << " around neighbourhood of " << p.second << " but not " << t.second << '\n';
    *_imp->proof_stream << "setlvl 1;\n";
    _imp->doing_hom_colour_proof = true;
    _imp->hom_colour_proof_p = p;
    _imp->hom_colour_proof_t = t;
}

auto Proof::start_hom_clique_proof(const NamedVertex & p, vector<NamedVertex> && p_clique, const NamedVertex & t, map<int, NamedVertex> && t_clique_neighbourhood) -> void
{
    _imp->p_clique = move(p_clique);
    _imp->t_clique_neighbourhood = move(t_clique_neighbourhood);

    *_imp->proof_stream << "% hom clique objective\n";
    vector<long> to_sum;
    for (auto & q : _imp->p_clique) {
        *_imp->proof_stream << "rup 1 ~x" << _imp->variable_mappings[pair{p.first, t.first}];
        for (auto & u : _imp->t_clique_neighbourhood)
            *_imp->proof_stream << " 1 x" << _imp->variable_mappings[pair{q.first, u.second.first}];
        *_imp->proof_stream << " >= 1 ;\n";
        to_sum.push_back(++_imp->proof_line);
    }

    *_imp->proof_stream << "pol";
    bool first = true;
    for (auto & t : to_sum) {
        *_imp->proof_stream << " " << t;
        if (! first)
            *_imp->proof_stream << " +";
        first = false;
    }
    *_imp->proof_stream << ";\n";
    _imp->objective_line = ++_imp->proof_line;

    *_imp->proof_stream << "% hom clique non edges for injectivity\n";

    for (auto & p : _imp->p_clique)
        for (auto & q : _imp->p_clique)
            if (p != q) {
                for (auto & [_, t] : _imp->t_clique_neighbourhood) {
                    *_imp->proof_stream << "rup 1 ~x" << _imp->variable_mappings[pair{p.first, t.first}] << " 1 ~x" << _imp->variable_mappings[pair{q.first, t.first}] << " >= 1 ;\n";
                    ++_imp->proof_line;
                    _imp->clique_for_hom_non_edge_constraints.emplace(pair{pair{p, t}, pair{q, t}}, _imp->proof_line);
                    _imp->clique_for_hom_non_edge_constraints.emplace(pair{pair{q, t}, pair{p, t}}, _imp->proof_line);
                }
            }

    *_imp->proof_stream << "% hom clique non edges for variables\n";

    for (auto & p : _imp->p_clique)
        for (auto & [_, t] : _imp->t_clique_neighbourhood) {
            for (auto & [_, u] : _imp->t_clique_neighbourhood) {
                if (t != u) {
                    *_imp->proof_stream << "rup 1 ~x" << _imp->variable_mappings[pair{p.first, t.first}] << " 1 ~x" << _imp->variable_mappings[pair{p.first, u.first}] << " >= 1 ;\n";
                    ++_imp->proof_line;
                    _imp->clique_for_hom_non_edge_constraints.emplace(pair{pair{p, t}, pair{p, u}}, _imp->proof_line);
                    _imp->clique_for_hom_non_edge_constraints.emplace(pair{pair{p, u}, pair{p, t}}, _imp->proof_line);
                }
            }
        }
}

auto Proof::finish_hom_clique_proof(const NamedVertex & p, const NamedVertex & t, unsigned size) -> void
{
    *_imp->proof_stream << "% end clique of size " << size << " around neighbourhood of " << p.second << " but not " << t.second << '\n';
    *_imp->proof_stream << "setlvl 0;\n";
    *_imp->proof_stream << "rup 1 ~x" << _imp->variable_mappings[pair{p.first, t.first}] << " >= 1 ;\n";
    wipe_level(1);
    ++_imp->proof_line;
    _imp->doing_hom_colour_proof = false;
    _imp->clique_for_hom_non_edge_constraints.clear();
}

auto Proof::add_hom_clique_non_edge(
    const NamedVertex & pp,
    const NamedVertex & tt,
    const vector<NamedVertex> & p_clique,
    const NamedVertex & t,
    const NamedVertex & u) -> void
{
    *_imp->proof_stream << "% hom clique non edges for " << t.second << " " << u.second << '\n';
    for (auto & p : p_clique) {
        for (auto & q : p_clique) {
            if (p != q) {
                *_imp->proof_stream << "rup 1 ~x" << _imp->variable_mappings[pair{pp.first, tt.first}]
                                    << " 1 ~x" << _imp->variable_mappings[pair{p.first, t.first}]
                                    << " 1 ~x" << _imp->variable_mappings[pair{q.first, u.first}] << " >= 1 ;\n";
                ++_imp->proof_line;
                _imp->clique_for_hom_non_edge_constraints.emplace(pair{pair{p, t}, pair{q, u}}, _imp->proof_line);
                _imp->clique_for_hom_non_edge_constraints.emplace(pair{pair{q, u}, pair{p, t}}, _imp->proof_line);
            }
        }
    }
}

auto Proof::mcs_bound(
    const vector<pair<set<int>, set<int>>> & partitions) -> void
{
    *_imp->proof_stream << "% failed bound\n";

    vector<string> to_sum;
    for (auto & [l, r] : partitions) {
        if (r.size() >= l.size())
            continue;

        *_imp->proof_stream << "pol";
        bool first = true;
        for (auto & v : l) {
            *_imp->proof_stream << " " << _imp->at_least_one_value_constraints[v];
            if (first)
                first = false;
            else
                *_imp->proof_stream << " +";
        }
        for (auto & v : r)
            *_imp->proof_stream << " " << _imp->injectivity_constraints[v] << " +";

        *_imp->proof_stream << ";\n";
        to_sum.push_back(to_string(++_imp->proof_line));
    }

    if (! to_sum.empty()) {
        *_imp->proof_stream << "pol " << _imp->objective_line;
        for (auto & t : to_sum)
            *_imp->proof_stream << " " << t << " +";
        *_imp->proof_stream << ";\n";
        ++_imp->proof_line;
    }
}

auto Proof::create_connected_constraints(int p, int t, const function<auto(int, int)->bool> & adj) -> void
{
    _imp->model_stream << "* selected vertices must be connected, walk 1\n";
    int mapped_to_null = t;

    for (int v = 0; v < p; ++v)
        for (int w = 0; w < v; ++w) {
            string n = "conn1_" + to_string(v) + "_" + to_string(w);
            _imp->connected_variable_mappings.emplace(tuple{1, v, w}, n);
            if (! adj(v, w)) {
                // v not adjacent to w, so the walk does not exist
                _imp->model_stream << "1 ~x" << n << " >= 1 ;\n";
                ++_imp->nb_constraints;
            }
            else {
                // v = null -> the walk does not exist
                _imp->model_stream << "1 ~x" << n << " 1 ~x" << _imp->variable_mappings[pair{v, mapped_to_null}] << " >= 1 ;\n";
                // w = null -> the walk does not exist
                _imp->model_stream << "1 ~x" << n << " 1 ~x" << _imp->variable_mappings[pair{w, mapped_to_null}] << " >= 1 ;\n";
                // either v = null, or w = null, or the walk exists
                _imp->model_stream << "1 x" << n << " 1 x" << _imp->variable_mappings[pair{v, mapped_to_null}]
                                   << " 1 x" << _imp->variable_mappings[pair{w, mapped_to_null}] << " >= 1 ;\n";
                _imp->nb_constraints += 3;
            }
        }

    int last_k = 0;
    for (int k = 2;; k *= 2) {
        last_k = k;
        _imp->model_stream << "* selected vertices must be connected, walk " << k << '\n';
        for (int v = 0; v < p; ++v)
            for (int w = 0; w < v; ++w) {
                string n = "conn" + to_string(k) + "_" + to_string(v) + "_" + to_string(w);
                _imp->connected_variable_mappings.emplace(tuple{k, v, w}, n);

                vector<string> ors;
                for (int u = 0; u < p; ++u) {
                    if (v != w && v != u && u != w) {
                        string m = "conn" + to_string(k) + "_" + to_string(v) + "_" + to_string(w) + "_via_" + to_string(u);
                        ors.push_back(m);
                        _imp->connected_variable_mappings_aux.emplace(tuple{k, v, w, u}, m);
                        // either the first half walk exists, or the via term is false
                        _imp->model_stream << "1 x" << _imp->connected_variable_mappings[tuple{k / 2, max(u, v), min(u, v)}]
                                           << " 1 ~x" << m << " >= 1 ;\n";
                        // either the second half walk exists, or the via term is false
                        _imp->model_stream << "1 x" << _imp->connected_variable_mappings[tuple{k / 2, max(u, w), min(u, w)}]
                                           << " 1 ~x" << m << " >= 1 ;\n";
                        // one of the half walks is false, or the via term must be true
                        _imp->model_stream << "1 x" << m
                                           << " 1 ~x" << _imp->connected_variable_mappings[tuple{k / 2, max(v, u), min(v, u)}]
                                           << " 1 ~x" << _imp->connected_variable_mappings[tuple{k / 2, max(u, w), min(u, w)}] << " >= 1 ;\n";
                        _imp->nb_constraints += 3;
                    }
                }

                // one of the vias must be true, or a shorter walk exists, or the entry is false
                _imp->model_stream << "1 ~x" << n;
                for (auto & o : ors)
                    _imp->model_stream << " 1 x" << o;
                _imp->model_stream << " 1 x" << _imp->connected_variable_mappings[tuple{k / 2, v, w}];
                _imp->model_stream << " >= 1 ;\n";
                ++_imp->nb_constraints;

                // if the entry is false, then all of the vias must be false and the shorter walk must be false
                for (auto & o : ors) {
                    _imp->model_stream << "1 x" << n << " 1 ~x" << o << " >= 1 ;\n";
                    ++_imp->nb_constraints;
                }
                _imp->model_stream << "1 x" << n << " 1 ~x" << _imp->connected_variable_mappings[tuple{k / 2, v, w}] << " >= 1 ;\n";
                ++_imp->nb_constraints;
            }

        if (k >= min(p, t))
            break;
    }

    _imp->model_stream << "* if two vertices are used, they must be connected\n";
    for (int v = 0; v < p; ++v)
        for (int w = 0; w < v; ++w) {
            _imp->model_stream << "1 x" << _imp->variable_mappings[pair{v, mapped_to_null}]
                               << " 1 x" << _imp->variable_mappings[pair{w, mapped_to_null}];
            auto var = _imp->connected_variable_mappings.find(tuple{last_k, v, w});
            if (var != _imp->connected_variable_mappings.end())
                _imp->model_stream << " 1 x" << _imp->connected_variable_mappings[tuple{last_k, v, w}];
            _imp->model_stream << " >= 1 ;\n";
            ++_imp->nb_constraints;
        }
}

auto Proof::not_connected_in_underlying_graph(const vector<int> & x, int y) -> void
{
    *_imp->proof_stream << "rup 1 ~x" << _imp->binary_variable_mappings[y];
    for (auto & v : x)
        *_imp->proof_stream << " 1 ~x" << _imp->binary_variable_mappings[v];
    *_imp->proof_stream << " >= 1 ;\n";
    ++_imp->proof_line;
}

auto Proof::has_clique_model() const -> bool
{
    return _imp->clique_encoding;
}

auto Proof::create_clique_encoding(
    const vector<pair<int, int>> & enc,
    const vector<pair<int, int>> & zero_in_proof_objectives) -> void
{
    _imp->clique_encoding = true;
    for (unsigned i = 0; i < enc.size(); ++i)
        _imp->binary_variable_mappings.emplace(i, _imp->variable_mappings[enc[i]]);

    _imp->zero_in_proof_objectives = zero_in_proof_objectives;
    _imp->doing_mcs_by_clique = true;
}

auto Proof::create_clique_nonedge(int v, int w) -> void
{
    *_imp->proof_stream << "rup 1 ~x" << _imp->binary_variable_mappings[v]
                        << " 1 ~x" << _imp->binary_variable_mappings[w] << " >= 1 ;\n";
    ++_imp->proof_line;
    _imp->non_edge_constraints.emplace(pair{v, w}, to_string(_imp->proof_line));
    _imp->non_edge_constraints.emplace(pair{w, v}, to_string(_imp->proof_line));
}

auto Proof::create_clique_encoding_for_hom(const vector<string> & variable_names, long objective_line,
    function<auto(int, int)->string> non_edge) -> void
{
    _imp->clique_encoding = true;
    for (unsigned i = 0; i < variable_names.size(); ++i)
        _imp->binary_variable_mappings.emplace(i, variable_names[i]);
    _imp->objective_line = objective_line;
    _imp->lazy_non_edge = move(non_edge);
}

auto Proof::has_lazy_non_edges() const -> bool
{
    return bool(_imp->lazy_non_edge);
}

auto Proof::clique_branching_on(int v, const vector<int> & non_neighbours) -> void
{
    vector<pair<int, int>> needed;
    for (auto & w : non_neighbours)
        needed.emplace_back(v, w);
    ensure_non_edges(needed);
}

auto Proof::ensure_non_edges(const vector<pair<int, int>> & pairs) -> void
{
    bool switched_level = false;
    for (auto & [a, b] : pairs) {
        if (_imp->non_edge_constraints.contains(pair{a, b}))
            continue;

        // a non-edge is true of the whole problem, so it goes at the top level, where the
        // wiplvl that tidies up a search subtree will not take it away
        if (! switched_level && 0 != _imp->active_level) {
            *_imp->proof_stream << "setlvl 0;\n";
            switched_level = true;
        }

        auto label = _imp->lazy_non_edge(a, b);
        _imp->non_edge_constraints.emplace(pair{a, b}, label);
        _imp->non_edge_constraints.emplace(pair{b, a}, label);
    }

    if (switched_level)
        *_imp->proof_stream << "setlvl " << _imp->active_level << ";\n";
}

auto Proof::super_extra_verbose() const -> bool
{
    return _imp->super_extra_verbose;
}

auto Proof::begin_deletion_subproof(const string & deletion) -> long
{
    *_imp->proof_stream << deletion << "\n";
    return ++_imp->proof_line;
}

auto Proof::begin_subproof(const string & line) -> long
{
    return begin_deletion_subproof(line);
}

auto Proof::end_subproof_with_result() -> long
{
    *_imp->proof_stream << "qed : -1 ;\n";
    return ++_imp->proof_line;
}

auto Proof::change_assignment_variables(const vector<vector<string>> & names, const vector<string> & at_least_one_value,
    const vector<string> & at_most_one_value, const vector<string> & injectivity) -> void
{
    for (auto & [assignment, name] : _imp->variable_mappings)
        name = names.at(assignment.first).at(assignment.second);
    for (auto & [p, label] : _imp->at_least_one_value_constraints)
        label = at_least_one_value.at(p);
    for (auto & [p, label] : _imp->at_most_one_value_constraints)
        label = at_most_one_value.at(p);
    for (auto & [t, label] : _imp->injectivity_constraints)
        label = injectivity.at(t);
}

auto Proof::at_level_zero(const function<void()> & f) -> void
{
    auto level = _imp->active_level;
    if (0 != level)
        *_imp->proof_stream << "setlvl 0;\n";
    _imp->active_level = 0;
    f();
    if (0 != level)
        *_imp->proof_stream << "setlvl " << level << ";\n";
    _imp->active_level = level;
}

auto Proof::assumption_suffix() const -> string
{
    return _imp->split_assumption ? " 1 ~" + *_imp->split_assumption : "";
}

auto Proof::set_split_assumption(optional<string> assumption) -> optional<string>
{
    std::swap(assumption, _imp->split_assumption);
    return assumption;
}
