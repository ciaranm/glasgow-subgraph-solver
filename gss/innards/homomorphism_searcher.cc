#include <gss/counting_statement.hh>
#include <gss/innards/cheap_all_different.hh>
#include <gss/innards/homomorphism_proofs.hh>
#include <gss/innards/homomorphism_searcher.hh>
#include <gss/innards/proof.hh>
#include <gss/innards/split_proof.hh>

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

using namespace gss;
using namespace gss::innards;

using std::make_optional;
using std::max;
using std::min;
using std::move;
using std::mt19937;
using std::nullopt;
using std::numeric_limits;
using std::optional;
using std::pair;
using std::string;
using std::swap;
using std::to_string;
using std::uniform_int_distribution;
using std::vector;

namespace
{
    // Splitting into components (see split_into_components and dev_docs/split-counting.md)
    // is described in these terms. The clash set is the target vertices that vertices in two
    // different components could both take, together with any enclosing split's clash set. A
    // component solution's footprint is the members of the clash set that it uses. Footprints
    // are held by pattern vertex: for each vertex of some list, its image, or -1 if that is
    // not in the clash set. So two solutions that use the same members of the clash set at
    // different vertices have different footprints here. A table gives the number of
    // solutions with each footprint.
    struct FootprintHash
    {
        auto operator()(const vector<int> & key) const -> size_t
        {
            size_t result = key.size();
            for (auto k : key)
                result = (result * 1000003u) ^ size_t(unsigned(k));
            return result;
        }
    };

    using FootprintCounts = std::unordered_map<vector<int>, loooong, FootprintHash>;

    // A table's entries in order of footprint. Anything that writes statement nodes or proof
    // lines while going over a table goes in this order, so that what it writes does not
    // depend on the hash table's layout, which differs between standard libraries.
    template <typename Map_>
    auto in_key_order(const Map_ & map) -> vector<const typename Map_::value_type *>
    {
        vector<const typename Map_::value_type *> result;
        result.reserve(map.size());
        for (auto & entry : map)
            result.push_back(&entry);
        std::sort(result.begin(), result.end(), [](auto * a, auto * b) { return a->first < b->first; });
        return result;
    }

    // A table that is finished, which does not change again, and so is shared between the
    // caches and whatever uses it: the entries in order of footprint, with these keys end to
    // end.
    struct FinishedTable
    {
        unsigned width;
        vector<int> keys;
        vector<loooong> counts;

        // For each entry and each position in the key, the next entry whose key differs from
        // this one's there or before. Entries that agree on the first few positions are next
        // to each other, so this steps over all those that share whatever was wrong there.
        vector<unsigned> past;

        FinishedTable(unsigned w, const FootprintCounts & from) :
            width(w),
            past(w * from.size())
        {
            keys.reserve(w * from.size());
            counts.reserve(from.size());
            for (auto * entry : in_key_order(from)) {
                keys.insert(keys.end(), entry->first.begin(), entry->first.end());
                counts.push_back(entry->second);
            }
            for (auto i = counts.size(); i-- > 0;) {
                bool same = i + 1 < counts.size();
                for (unsigned p = 0; p < width; ++p) {
                    same = same && keys[i * width + p] == keys[(i + 1) * width + p];
                    past[i * width + p] = same ? past[(i + 1) * width + p] : i + 1;
                }
            }
        }

        auto size() const -> std::size_t
        {
            return counts.size();
        }
        auto empty() const -> bool
        {
            return counts.empty();
        }
        auto key(std::size_t i) const -> std::span<const int>
        {
            return {keys.data() + i * width, width};
        }
        auto key_vector(std::size_t i) const -> vector<int>
        {
            return {keys.begin() + i * width, keys.begin() + (i + 1) * width};
        }
    };

    // With a counting statement, the statement node for each entry of a table.
    using FootprintGates = std::unordered_map<vector<int>, int, FootprintHash>;

    // A split's subproblem, as a cache key: see split_into_components.
    using CacheKey = vector<unsigned long long>;

    struct CacheKeyHash
    {
        auto operator()(const CacheKey & key) const -> size_t
        {
            size_t result = key.size();
            for (auto k : key)
                result = (result * 1000003u) ^ size_t(k ^ (k >> 32));
            return result;
        }
    };

    auto append_to_key(CacheKey & key, const SVOBitset & bits) -> void
    {
        key.insert(key.end(), bits.words(), bits.words() + bits.number_of_words());
    }

    // The disjunction of these nodes, each with its distinct footprint over these vertices,
    // as a tree of disjunctions each telling its children apart by one vertex: the first
    // where the footprints differ. A -1 in a footprint is an image outside the clash set, so
    // not any of the members of it that another child has there.
    //
    // With paths, also for each item, by its position, the disjunctions above it, so that the
    // proof can go from an item's node up to the root by their gates' rows.
    auto told_apart_disjunction(SplitProof & split_proof, vector<pair<vector<int>, int>> items, const vector<unsigned> & vertices,
        vector<vector<int>> * paths = nullptr) -> int
    {
        if (paths)
            paths->assign(items.size(), {});
        auto build = [&](auto & self, vector<pair<pair<vector<int>, int>, unsigned>> here) -> int {
            if (1 == here.size())
                return here[0].first.second;
            unsigned p = 0;
            while (std::all_of(here.begin(), here.end(), [&](const auto & i) { return i.first.first.at(p) == here[0].first.first.at(p); }))
                ++p;
            std::map<int, vector<pair<pair<vector<int>, int>, unsigned>>> groups;
            vector<unsigned> positions;
            for (auto & i : here) {
                positions.push_back(i.second);
                groups[i.first.first[p]].push_back(move(i));
            }
            vector<int> children, values;
            for (auto & [value, group] : groups) {
                values.push_back(value);
                children.push_back(self(self, move(group)));
            }
            auto node = split_proof.disjunction(children, int(vertices.at(p)), values);
            if (paths)
                for (auto i : positions)
                    (*paths)[i].push_back(node);
            return node;
        };
        vector<pair<pair<vector<int>, int>, unsigned>> numbered;
        for (unsigned i = 0; i < items.size(); ++i)
            numbered.emplace_back(move(items[i]), i);
        return build(build, move(numbered));
    }
}

namespace gss::innards
{
    // What a split contributes to the enclosing component's table (or, at the top, to the
    // count): a table itself, by footprint over layout, which is the enclosing table's
    // vertices among those unassigned at the split. Empty if the split has no solutions.
    struct SplitResult
    {
        vector<unsigned> layout;
        std::shared_ptr<const FinishedTable> combined = std::make_shared<FinishedTable>(0, FootprintCounts{});

        // With a counting statement: each entry's node, and the assumption that the split's
        // vertices stay within their domains, under which the entries' nodes cover every
        // solution.
        FootprintGates gates;
        string assumption;
    };

    // A component's table, and with a counting statement, as for SplitResult.
    struct ComponentResult
    {
        std::shared_ptr<const FinishedTable> table;
        FootprintGates gates;
        string assumption;
        // the line saying that under the assumption, the solutions lie in one of the nodes
        long line = 0;
    };

    // A split's result, and a component's table, depend only on the domains of the vertices
    // involved and on which members of the clash set the table keeps for each, not on how the
    // search got there, so each is cached on exactly those.
    struct SplitCaches
    {
        std::unordered_map<CacheKey, SplitResult, CacheKeyHash> splits;
        std::unordered_map<CacheKey, ComponentResult, CacheKeyHash> components;

        // Splits that were abandoned for being too large, so as not to try them again. Only
        // ever a hint: whether a split is too large also depends on what is around it.
        std::unordered_set<CacheKey, CacheKeyHash> too_large;

        unsigned long long split_hits = 0, component_hits = 0;

        // Roughly what the caches hold, and how many times they have been emptied for
        // reaching HomomorphismParams::split_cache_limit.
        unsigned long long bytes = 0, clears = 0;

        // While a split that could be abandoned is under way, the results added since the
        // outermost such split began. If one is abandoned, those from inside it go with it:
        // with a counting statement, they are made of nodes that are being taken back, and
        // without one, they go too, so that the search is the same either way.
        struct Inserted
        {
            bool is_split;
            const CacheKey * key;
            unsigned long long bytes;
        };
        vector<Inserted> inserted;
        unsigned tentative = 0;
        unsigned long long evictions = 0;

        auto note_inserted(bool is_split, const CacheKey & key, unsigned long long entry_bytes) -> void
        {
            if (tentative)
                inserted.push_back(Inserted{is_split, &key, entry_bytes});
        }

        // Everything since there were this many, unless the caches have been emptied since
        // then, in which case everything.
        auto evict_since(std::size_t start, unsigned long long clears_then) -> void
        {
            if (clears != clears_then)
                start = 0;
            for (; inserted.size() > start; inserted.pop_back()) {
                auto & i = inserted.back();
                if (i.is_split)
                    splits.erase(splits.find(*i.key));
                else
                    components.erase(components.find(*i.key));
                bytes -= i.bytes;
                ++evictions;
            }
        }

        // Make room for an entry of about this many bytes: emptying the caches loses only
        // the work in them, since every entry can be worked out again.
        auto make_room(unsigned long long entry_bytes, unsigned long long limit) -> void
        {
            if (bytes + entry_bytes > limit && bytes > 0) {
                splits.clear();
                components.clear();
                too_large.clear();
                inserted.clear();
                bytes = 0;
                ++clears;
            }
            bytes += entry_bytes;
        }
    };

    // Roughly the memory a cache entry takes, counting the keys and each count's digits.
    auto approximate_bytes(const CacheKey & key, const FinishedTable & table) -> unsigned long long
    {
        return 192 + 8 * key.size() + table.size() * (48 + 8 * table.width);
    }

    // What worth_splitting works in, kept from one call to the next so that a node that is
    // not split allocates nothing. Bitsets here are bare words at their real width: a
    // SVOBitset works on all of its inline words whatever its size, which is several times
    // the work for the pattern and target sizes this runs on.
    struct SplitScreen
    {
        using Word = unsigned long long;
        static constexpr unsigned bits_per_word = 64;

        unsigned pattern_words, target_words;

        // For each pattern vertex, those it is related to: see pattern_related_row.
        vector<Word> rows;

        vector<Word> unvisited, images, in_some, in_two;
        vector<int> component;
        vector<unsigned> todo;

        explicit SplitScreen(const HomomorphismModel & model) :
            pattern_words((model.pattern_size + bits_per_word - 1) / bits_per_word),
            target_words((model.target_size + bits_per_word - 1) / bits_per_word),
            rows(model.pattern_size * pattern_words),
            unvisited(pattern_words),
            in_some(target_words),
            in_two(target_words),
            component(model.pattern_size)
        {
            for (unsigned v = 0; v < model.pattern_size; ++v) {
                auto row = model.pattern_related_row(v);
                std::copy(row.words(), row.words() + pattern_words, rows.begin() + v * pattern_words);
            }
        }
    };

    // How many solutions one component of a split has with each footprint, over the vertices
    // that could take a member of the clash set: those that could clash with another
    // component, and those the enclosing table needs, if this split is itself inside a
    // component. An image outside the clash set is -1, so solutions that differ only there
    // share an entry.
    struct ComponentTable
    {
        // ascending
        vector<unsigned> vertices;

        // For each of vertices, the members of the clash set that it could take. Those that
        // come from an enclosing split are as they were at that split, so some may have
        // gone from the vertex's domain since.
        vector<SVOBitset> clash_values;

        FootprintCounts counts;

        auto index_of(unsigned v) const -> optional<unsigned>
        {
            auto i = std::lower_bound(vertices.begin(), vertices.end(), v);
            if (i == vertices.end() || *i != v)
                return nullopt;
            return unsigned(i - vertices.begin());
        }

        auto image(unsigned i, int t) const -> int
        {
            return (t != -1 && clash_values[i].test(t)) ? t : -1;
        }
    };
}

HomomorphismSearcher::HomomorphismSearcher(const HomomorphismModel & m, const HomomorphismParams & p,
    const DuplicateSolutionFilterer & d, const std::shared_ptr<Proof> & f,
    Watches<HomomorphismAssignment, HomomorphismAssignmentWatchTable> & w) :
    model(m),
    params(p),
    _duplicate_solution_filterer(d),
    proof(f),
    _record_filter_activations(p.record_filter_activations),
    _verbose_proof_comments(f && f->super_extra_verbose()),
    _track_removals(p.record_filter_activations || (f && f->super_extra_verbose())),
    _filter_activations(m.max_graphs),
    watches(w)
{
    set_seed(params.heuristic_seed);
    _splitting = params.split_components.has_value();

    if (might_have_watches(params)) {
        watches.table.target_size = model.target_size;
        watches.table.data.resize(model.pattern_size * model.target_size);
    }

    if (params.variable_ordering_heuristic == VariableOrdering::DomWdeg) {
        _pair_weights.resize(model.pattern_size);
        _vertex_weights.resize(model.pattern_size, 0.0);
        _total_weights.resize(model.pattern_size, 0.0);
        _unassigned_stamp.resize(model.pattern_size, 0);
        // every pattern edge is a constraint, initially of weight one
        for (unsigned v = 0; v < model.pattern_size; ++v)
            for (unsigned w = 0; w < model.pattern_size; ++w)
                if (v != w && ((model.pattern_adjacency_bits(v, w) & 1u) || (model.pattern_adjacency_bits(w, v) & 1u)))
                    _pair_weights[v].emplace_back(w, 1.0);
        for (unsigned v = 0; v < model.pattern_size; ++v)
            _total_weights[v] = double(_pair_weights[v].size());
    }

    if (params.value_saving)
        _saved_values.resize(model.pattern_size, -1);

    auto make_ranks = [](const vector<unsigned> & order, unsigned size) {
        vector<unsigned> ranks;
        if (! order.empty()) {
            ranks.resize(size, not_ranked);
            for (unsigned i = 0; i < order.size(); ++i)
                ranks[order[i]] = min(ranks[order[i]], i);
        }
        return ranks;
    };
    _branch_first_ranks = make_ranks(model.branch_first_on, model.pattern_size);
    _assign_first_ranks = make_ranks(model.branch_assigning_first, model.target_size);

    auto make_orbits = [&](unsigned size, const vector<Permutation> & automorphisms, bool exact) -> std::unique_ptr<StabiliserOrbits> {
        if (automorphisms.empty())
            return nullptr;
        return std::make_unique<StabiliserOrbits>(size, automorphisms,
            ! exact ? Stabilisers::FixingGenerators : params.count_solutions ? Stabilisers::CertainlyExact
                                                                             : Stabilisers::Exact);
    };
    _pattern_orbits = make_orbits(model.pattern_size, model.pattern_automorphisms, params.exact_pattern_stabilisers);
    _target_orbits = make_orbits(model.target_size, model.target_automorphisms, params.exact_target_stabilisers);
    if ((_pattern_orbits || _target_orbits) && (Symmetries::Skip == params.pattern_symmetries || Symmetries::Skip == params.target_symmetries))
        _skips.resize(model.pattern_size * model.target_size, 0);
}

auto HomomorphismSearcher::images_of_refuted(const HomomorphismAssignments & assignments, unsigned branch_v, unsigned value) -> SymmetricImages
{
    static const auto nothing = std::make_shared<const StabiliserOrbits::Orbit>();
    auto start = std::chrono::steady_clock::now();
    // Only the decisions have to be fixed. What was propagated from them follows from them.
    _decided_vertices.clear();
    _decided_values.clear();
    for (auto & a : assignments)
        if (a.is_decision) {
            _decided_vertices.push_back(a.assignment.pattern_vertex);
            _decided_values.push_back(a.assignment.target_vertex);
        }
    SymmetricImages result{
        _pattern_orbits ? _pattern_orbits->orbit(_decided_vertices, branch_v) : nothing,
        _target_orbits ? _target_orbits->orbit(_decided_values, value) : nothing};
    _symmetry_orbits_time += std::chrono::steady_clock::now() - start;
    return result;
}

auto HomomorphismSearcher::count_symmetric_solutions(const HomomorphismAssignments & assignments, loooong & solution_count) -> void
{
    static const loooong one{1};
    auto & size = _orbit_size_products.empty() ? one : _orbit_size_products.back();

    loooong divisor{1};
    for (auto & d : _shared_decisions) {
        unsigned long shared = 0;
        for (auto v : d.vertices)
            if (auto t = assignments.value_of(v); t && d.values.test(*t))
                ++shared;
        if (1 != shared)
            divisor *= loooong{shared};
    }

    ++_symmetric_solutions_found;
    if (divisor == one)
        solution_count += size;
    else {
        ++_symmetric_solutions_divided;
        _counts_by_divisor[divisor] += size;
    }
}

auto HomomorphismSearcher::finish_counting_symmetric_solutions(loooong & solution_count, bool complete) -> void
{
    if (_counts_by_divisor.empty())
        return;

    loooong divisor{1}, total{0};
    for (auto & [d, _] : _counts_by_divisor)
        divisor *= d / gcd(divisor, d);
    for (auto & [d, count] : _counts_by_divisor)
        total.add_product(count, divisor / d);
    auto whole = total / divisor;
    if (complete && whole * divisor != total)
        throw std::logic_error{"counting with symmetries did not give a whole number"};
    solution_count += whole;
    _counts_by_divisor.clear();
}

auto HomomorphismSearcher::prove_images_of_refuted(const HomomorphismAssignments & assignments, const Domains & domains,
    unsigned branch_v, unsigned value) -> void
{
    // each with the permutation that takes us there, if it is not where we started
    using Images = vector<pair<unsigned, optional<Permutation>>>;
    auto images = [](StabiliserOrbits * orbits, const vector<unsigned> & decided, unsigned from) {
        Images result;
        result.emplace_back(from, nullopt);
        if (orbits)
            for (auto & [to, permutation] : orbits->orbit_with_representatives(decided, from))
                result.emplace_back(to, move(permutation));
        return result;
    };
    auto vertices = images(_pattern_orbits.get(), _decided_vertices, branch_v);
    auto values = images(_target_orbits.get(), _decided_values, value);

    vector<const HomomorphismDomain *> domain_of(model.pattern_size, nullptr);
    for (auto & d : domains)
        if (! d.fixed)
            domain_of[d.v] = &d;

    auto decisions = assignments_as_proof_decisions(assignments);
    decisions.emplace_back(int(branch_v), int(value));
    optional<int> refuted;
    for (auto & [v, v_permutation] : vertices)
        for (auto & [t, t_permutation] : values) {
            if (v == branch_v && t == value)
                continue;
            // Only if this is still possible: otherwise, unit propagation already knows.
            bool possible = domain_of[v] && domain_of[v]->values.test(t) && (_skips.empty() || 0 == _skips[v * model.target_size + t]);
            if (! possible && ! assignments.contains({v, t}))
                continue;
            if (! refuted)
                refuted = proof->refuted(decisions);
            auto image_decisions = decisions;
            image_decisions.back() = pair{int(v), int(t)};
            proof->exclude_image(*refuted, image_decisions, v_permutation ? &*v_permutation : nullptr, t_permutation ? &*t_permutation : nullptr);
        }
}

auto HomomorphismSearcher::bump_pair_weight(unsigned v, unsigned w) -> void
{
    auto bump = [&](unsigned a, unsigned b) {
        _total_weights[a] += 1.0;
        for (auto & [c, weight] : _pair_weights[a])
            if (c == b) {
                weight += 1.0;
                return;
            }
        _pair_weights[a].emplace_back(b, 1.0);
    };
    bump(v, w);
    bump(w, v);
}

auto HomomorphismSearcher::bump_vertex_weight(unsigned v) -> void
{
    _vertex_weights[v] += 1.0;
    _total_weights[v] += 1.0;
}

auto HomomorphismSearcher::note_adjacency_failure(unsigned assigned, unsigned wiped) -> void
{
    if (_pair_weights.empty())
        return;

    // the pair is a constraint if it is adjacent in any graph (or always, if induced);
    // otherwise only injectivity relates them
    if (params.induced || model.pattern_adjacency_bits(assigned, wiped) || model.pattern_adjacency_bits(wiped, assigned))
        bump_pair_weight(assigned, wiped);
    else {
        bump_vertex_weight(assigned);
        bump_vertex_weight(wiped);
    }
}

auto HomomorphismSearcher::weighted_degree(unsigned v) const -> double
{
    double result = _vertex_weights[v];
    for (auto & [w, weight] : _pair_weights[v])
        if (_unassigned_stamp[w] == _current_stamp)
            result += weight;
    return result;
}

auto HomomorphismSearcher::note_saved_assignment(const HomomorphismAssignments & assignments, std::size_t size) -> void
{
    if (_saved_values.empty() || size <= _saved_size)
        return;

    _saved_size = size;
    fill(_saved_values.begin(), _saved_values.end(), -1);
    for (std::size_t i = 0; i < size; ++i)
        _saved_values[assignments[i].assignment.pattern_vertex] = int(assignments[i].assignment.target_vertex);
}

HomomorphismSearcher::~HomomorphismSearcher() = default;

auto HomomorphismSearcher::assignments_as_proof_decisions(const HomomorphismAssignments & assignments) const -> vector<pair<int, int>>
{
    // inside a split's component search, only the decisions it made itself
    vector<pair<int, int>> trail;
    for (auto i = _decision_base; i < assignments.size(); ++i)
        if (assignments[i].is_decision)
            trail.emplace_back(assignments[i].assignment.pattern_vertex, assignments[i].assignment.target_vertex);
    return trail;
}

auto HomomorphismSearcher::statement_line(const HomomorphismAssignments & assignments, const vector<string> & literals) -> long
{
    if (! proof)
        return 0;
    string line = "rup";
    for (auto & [v, t] : assignments_as_proof_decisions(assignments))
        line += " 1 ~x" + proof->variable_name(v, t);
    line += proof->assumption_suffix();
    for (auto & l : literals)
        line += " 1 " + l;
    return proof->emit_proof_line(line + " >= 1 ;");
}

auto HomomorphismSearcher::set_split_proof(SplitProof * split_proof) -> void
{
    _split_proof = split_proof;
}

auto HomomorphismSearcher::set_splitting(bool splitting) -> void
{
    _splitting = splitting && params.split_components;
}

auto HomomorphismSearcher::statement_entries() const -> const StatementEntries &
{
    return _entries;
}

auto HomomorphismSearcher::forget_statement_entries() -> void
{
    _entries.clear();
}

auto HomomorphismSearcher::add_contributions(const HomomorphismAssignments & assignments, std::size_t assignments_size,
    std::map<vector<int>, vector<pair<int, int>>> & contributions) -> void
{
    // The child's line has gone with its level, so this is the child's line again, one
    // decision up, with each of the child's nodes behind what the child assigned. The
    // decisions give those values by unit propagation.
    auto child_entries = move(_entries);
    _entries.clear();
    vector<string> gates;
    if (! child_entries.empty()) {
        vector<pair<int, int>> assigned;
        for (auto i = assignments_size; i < assignments.size(); ++i)
            assigned.emplace_back(assignments[i].assignment.pattern_vertex, assignments[i].assignment.target_vertex);
        auto cube = _split_proof->cube(assigned);
        for (auto & [key, node] : child_entries) {
            auto contribution = -1 == node ? cube : _split_proof->conjunction({cube, node});
            contributions[key].emplace_back(int(assignments[assignments_size].assignment.target_vertex), contribution);
            gates.push_back(_split_proof->gate(contribution));
        }
    }
    statement_line(assignments, gates);
}

auto HomomorphismSearcher::finish_statement_node(const HomomorphismAssignments & assignments, unsigned branch_v,
    const std::map<vector<int>, vector<pair<int, int>>> & contributions) -> void
{
    // every solution below here lies in one of these, one per footprint
    _entries.clear();
    vector<string> gates;
    for (auto & [key, children] : contributions) {
        vector<int> nodes, values;
        for (auto & [value, node] : children) {
            values.push_back(value);
            nodes.push_back(node);
        }
        _entries.emplace_back(key, _split_proof->disjunction(nodes, int(branch_v), values));
        gates.push_back(_split_proof->gate(_entries.back().second));
    }
    statement_line(assignments, gates);
}

auto HomomorphismSearcher::footprint(const HomomorphismAssignments & assignments) const -> vector<int>
{
    vector<int> key(_table->vertices.size(), -1);
    for (auto & a : assignments)
        if (auto i = _table->index_of(a.assignment.pattern_vertex))
            key[*i] = _table->image(*i, int(a.assignment.target_vertex));
    return key;
}

auto HomomorphismSearcher::add_to_table(const vector<int> & key, const loooong & count) -> void
{
    auto [where, inserted] = _table->counts.try_emplace(key);
    where->second += count;
    if (inserted)
        ++_table_entries;
}

auto HomomorphismSearcher::work_done(unsigned long long nodes) const -> unsigned long long
{
    // a search node takes very roughly as long as looking at this many pairs of entries
    return 1000 * nodes + _combining_pairs + 10 * _delivered_entries;
}

auto HomomorphismSearcher::out_of_work(unsigned long long nodes) const -> bool
{
    return double(work_done(nodes)) > _work_limit;
}

auto HomomorphismSearcher::tables_too_large() const -> bool
{
    return _table_entries > _table_limit;
}

auto HomomorphismSearcher::count_last_vertex(HomomorphismAssignments & assignments, const HomomorphismDomain & last,
    loooong & solution_count) -> SearchResult
{
    // Every constraint between the last vertex and an assigned one has been propagated into
    // its domain. Splitting refuses everything that is not propagated that way (induced
    // mappings, local injectivity, occur less than constraints, and the nogoods that restarts post), so
    // each value is a solution: this is what branching on it would find, one child per
    // value, without the children. With a table, the values in the clash set are counted one
    // by one and the rest together.
    ++_last_vertices;
    if (_table) {
        auto key = footprint(assignments);
        if (auto i = _table->index_of(last.v)) {
            auto clashing = last.values;
            clashing &= _table->clash_values[*i];
            auto n_clashing = clashing.count();
            for (auto t : clashing) {
                key[*i] = int(t);
                add_to_table(key, loooong{1});
            }
            if (last.count > n_clashing) {
                key[*i] = -1;
                add_to_table(key, loooong{static_cast<unsigned long>(last.count - n_clashing)});
            }
        }
        else
            add_to_table(key, loooong{static_cast<unsigned long>(last.count)});

        if (tables_too_large())
            return SearchResult::SplitTooLarge;
    }
    else
        solution_count += loooong{static_cast<unsigned long>(last.count)};

    // With a counting statement, the same lines and nodes as the children would have given:
    // each child's node is the cube of its decision alone, under its footprint.
    if (_split_proof) {
        std::map<vector<int>, vector<pair<int, int>>> contributions;
        auto assignments_size = assignments.size();
        for (auto t : last.values) {
            assignments.decide({last.v, unsigned(t)}, 0, int(last.count));
            _entries = {{_table ? footprint(assignments) : vector<int>{}, -1}};
            add_contributions(assignments, assignments_size, contributions);
            assignments.undo_to(assignments_size);
        }
        finish_statement_node(assignments, last.v, contributions);
    }

    return SearchResult::SatisfiableButKeepGoing;
}

auto HomomorphismSearcher::solution_in_proof_form(const HomomorphismAssignments & assignments) const -> vector<pair<NamedVertex, NamedVertex>>
{
    vector<pair<NamedVertex, NamedVertex>> solution;
    for (auto & a : assignments)
        solution.emplace_back(
            model.pattern_vertex_for_proof(a.assignment.pattern_vertex),
            model.target_vertex_for_proof(a.assignment.target_vertex));
    return solution;
}

auto HomomorphismSearcher::expand_to_full_result(const HomomorphismAssignments & assignments, VertexToVertexMapping & mapping) -> void
{
    for (auto & a : assignments)
        mapping.emplace(a.assignment.pattern_vertex, a.assignment.target_vertex);
}

auto HomomorphismSearcher::save_result(const HomomorphismAssignments & assignments, HomomorphismResult & result) -> void
{
    expand_to_full_result(assignments, result.mapping);

    string where = "where =";
    for (auto & a : assignments)
        where.append(" " + to_string(a.discrepancy_count) + "/" + to_string(a.choice_count));
    result.extra_stats.push_back(where);
}

auto HomomorphismSearcher::add_extra_stats(std::list<std::string> & stats) const -> void
{
    if (_record_filter_activations)
        _filter_activations.add_search_stats(stats);
    if (Symmetries::Order == params.pattern_symmetries) {
        stats.push_back("pattern_orbits_ordered = " + to_string(model.pattern_orbits_to_order.size()));
        stats.push_back("pattern_less_than_constraints = " + to_string(model.pattern_less_thans_in_convenient_order.size()));
        stats.push_back("pattern_automorphisms_time_us = " + to_string(model.pattern_automorphisms_time.count()));
    }
    else if (Symmetries::Ignore != params.pattern_symmetries) {
        stats.push_back("pattern_automorphism_generators = " + to_string(model.pattern_automorphisms.size()));
        stats.push_back("pattern_automorphisms_time_us = " + to_string(model.pattern_automorphisms_time.count()));
    }
    if (Symmetries::Ignore != params.target_symmetries) {
        stats.push_back("target_automorphism_generators = " + to_string(model.target_automorphisms.size()));
        stats.push_back("target_automorphisms_time_us = " + to_string(model.target_automorphisms_time.count()));
    }
    if (_pattern_orbits || _target_orbits || (Symmetries::Order != params.pattern_symmetries && Symmetries::Ignore != params.pattern_symmetries) || Symmetries::Ignore != params.target_symmetries) {
        stats.push_back("symmetry_orbits_time_us = " + to_string(std::chrono::duration_cast<std::chrono::microseconds>(_symmetry_orbits_time).count()));
        if (Symmetries::Skip == params.pattern_symmetries || Symmetries::Skip == params.target_symmetries)
            stats.push_back("symmetry_skipped_branches = " + to_string(_symmetry_skipped_branches));
        else {
            stats.push_back("symmetry_deletions = " + to_string(_symmetry_deletions));
            stats.push_back("symmetry_wipeouts = " + to_string(_symmetry_wipeouts));
            if (params.count_solutions) {
                stats.push_back("symmetry_solutions_found = " + to_string(_symmetric_solutions_found));
                stats.push_back("symmetry_solutions_divided = " + to_string(_symmetric_solutions_divided));
            }
        }
    }
    if (params.split_components) {
        stats.push_back("splits = " + to_string(_splits));
        stats.push_back("last_vertices = " + to_string(_last_vertices));
        stats.push_back("nested_splits = " + to_string(_nested_splits));
        stats.push_back("split_cache_hits = " + to_string(_split_caches ? _split_caches->split_hits : 0));
        stats.push_back("split_cache_entries = " + to_string(_split_caches ? _split_caches->splits.size() : 0));
        stats.push_back("component_cache_hits = " + to_string(_split_caches ? _split_caches->component_hits : 0));
        stats.push_back("component_cache_entries = " + to_string(_split_caches ? _split_caches->components.size() : 0));
        stats.push_back("split_cache_clears = " + to_string(_split_caches ? _split_caches->clears : 0));
        stats.push_back("split_pairs = " + to_string(_combining_pairs));
        stats.push_back("split_delivered_entries = " + to_string(_delivered_entries));
        stats.push_back("split_most_table_entries = " + to_string(_most_table_entries));
        if (params.split_table_limit) {
            stats.push_back("split_cache_evictions = " + to_string(_split_caches ? _split_caches->evictions : 0));
            stats.push_back("split_tried = " + to_string(_tried_splits));
            stats.push_back("split_tried_and_made = " + to_string(_tried_and_made));
            stats.push_back("split_abandoned = " + to_string(_abandoned_splits));
            stats.push_back("split_abandoned_for_pairs = " + to_string(_abandoned_for_pairs));
            stats.push_back("split_abandoned_for_work = " + to_string(_abandoned_for_work));
            stats.push_back("split_known_too_large = " + to_string(_known_too_large));
            stats.push_back("split_held_back = " + to_string(_held_back));
            stats.push_back("split_wasted_nodes = " + to_string(_wasted_nodes));
            stats.push_back("split_wasted_pairs = " + to_string(_wasted_pairs));
        }
    }
}

auto HomomorphismSearcher::restarting_search(
    HomomorphismAssignments & assignments,
    const Domains & domains,
    unsigned long long & nodes,
    unsigned long long & propagations,
    loooong & solution_count,
    int depth,
    RestartsSchedule & restarts_schedule) -> SearchResult
{
    if (proof && proof->super_extra_verbose()) {
        vector<pair<int, vector<int>>> proof_domains;
        for (auto & d : domains) {
            proof_domains.push_back(pair{int(d.v), vector<int>(d.values.begin(), d.values.end())});
        }
        model.proofs()->show_domains("entering depth " + to_string(depth), proof_domains);
    }

    if (params.timeout->should_abort())
        return SearchResult::Aborted;

    ++nodes;

    // find ourselves a domain, or succeed if we're all assigned
    const HomomorphismDomain * branch_domain = find_branch_domain(domains);
    if (! branch_domain) {
        if (_table) {
            auto key = footprint(assignments);
            add_to_table(key, loooong{1});
            if (tables_too_large())
                return SearchResult::SplitTooLarge;
            if (_split_proof)
                _entries = {{key, -1}};
            return SearchResult::SatisfiableButKeepGoing;
        }

        // Staging's first round under splitting counts its solutions without splitting, and
        // each one uses up its budget as a backtrack does. When that runs out, give up here,
        // before the solution is counted or logged: everything this round counted and wrote
        // is then taken back (see solve_homomorphism_problem), and the second round finds it
        // all again. A round that ends within its budget is the whole answer, and builds no
        // supplemental graphs.
        if (params.split_components && ! _splitting) {
            restarts_schedule.did_a_backtrack();
            if (restarts_schedule.should_restart()) {
                if (proof)
                    proof->back_up_to_top();
                return SearchResult::Restart;
            }
        }

        if (_split_proof)
            _entries = {{{}, -1}};
        else if (proof)
            proof->post_solution(solution_in_proof_form(assignments));

        if (params.count_solutions) {
            // we could be finding duplicate solutions, in threaded search
            if (_duplicate_solution_filterer(assignments)) {
                if (_pattern_orbits || _target_orbits)
                    count_symmetric_solutions(assignments, solution_count);
                else
                    ++solution_count;
                if (params.enumerate_callback) {
                    VertexToVertexMapping mapping;
                    expand_to_full_result(assignments, mapping);
                    if (! params.enumerate_callback(mapping))
                        return SearchResult::Satisfiable;
                }
            }

            return SearchResult::SatisfiableButKeepGoing;
        }
        else
            return SearchResult::Satisfiable;
    }

    // If a split is abandoned here, this is for putting back what that changes for the nodes
    // below, on the way out.
    struct RestoreOnExit
    {
        double & where;
        double value;
        ~RestoreOnExit()
        {
            where = value;
        }
    } restore_try_split_up_to{_try_split_up_to, _try_split_up_to};

    if (_splitting) {
        // an attempt at a split above here has used up its allowance, and will catch this
        if (out_of_work(nodes))
            return SearchResult::SplitTooLarge;
        if (1 == std::count_if(domains.begin(), domains.end(), [](const auto & d) { return ! d.fixed; }))
            return count_last_vertex(assignments, *branch_domain, solution_count);
        if (auto result = split_into_components(assignments, domains, branch_domain->v, nodes, propagations, solution_count, depth, restarts_schedule))
            return *result;
    }

    // pull out the remaining values in this domain for branching
    // sized by the domain, not the target: this happens at every node
    vector<int> branch_v;
    branch_v.reserve(branch_domain->count);
    for (auto f_v : branch_domain->values)
        branch_v.push_back(int(f_v));
    unsigned branch_v_end = branch_v.size();

    switch (params.value_ordering_heuristic) {
    case ValueOrdering::None:
        break;

    case ValueOrdering::Degree:
        degree_sort(branch_v, branch_v_end, false);
        break;

    case ValueOrdering::AntiDegree:
        degree_sort(branch_v, branch_v_end, true);
        break;

    case ValueOrdering::Biased:
        softmax_shuffle(branch_v, branch_v_end);
        break;

    case ValueOrdering::Random:
        shuffle(branch_v.begin(), branch_v.begin() + branch_v_end, global_rand);
        break;
    }

    if (! _saved_values.empty()) {
        int saved = _saved_values[branch_domain->v];
        if (saved != -1) {
            auto it = find(branch_v.begin(), branch_v.begin() + branch_v_end, saved);
            if (it != branch_v.begin() + branch_v_end)
                rotate(branch_v.begin(), it, it + 1);
        }
    }

    if (! _assign_first_ranks.empty())
        stable_sort(branch_v.begin(), branch_v.begin() + branch_v_end, [&](int a, int b) {
            return _assign_first_ranks[a] < _assign_first_ranks[b];
        });

    // After the ordering, so that skipping a value does not change the order of the rest.
    if (! _skips.empty()) {
        auto skipped = std::erase_if(branch_v, [&](int t) { return 0 != _skips[branch_domain->v * model.target_size + unsigned(t)]; });
        branch_v_end -= unsigned(skipped);
        _symmetry_skipped_branches += skipped;
    }

    // Deletions by symmetry are for the rest of this node, so they go in a copy of the domains,
    // made if there are any, and skips are taken back on the way out.
    Domains domains_after_deletions;
    const Domains * current_domains = &domains;
    struct UndoSkips
    {
        vector<unsigned> & skips;
        vector<unsigned> added;
        ~UndoSkips()
        {
            for (auto i : added)
                --skips[i];
        }
    } undo_skips{_skips, {}};

    // Once the branching vertex taking this value has been refuted, so have its images: every
    // vertex in the vertex's orbit taking every value in the value's orbit, under the automorphisms
    // that fix what has been decided. When counting, they have been finished with instead: their
    // solutions are counted by the ones that were found. Call this with only this node's assignments
    // made. Returns false if that leaves nothing in the whole node.
    const bool using_symmetries = _pattern_orbits || _target_orbits;
    SymmetricImages images;
    auto use_symmetries_of_refuted = [&](int value) -> bool {
        // when counting, we had to know before searching
        if (! params.count_solutions)
            images = images_of_refuted(assignments, branch_domain->v, unsigned(value));
        if (images.vertices->empty() && images.values->empty())
            return true;
        if (proof)
            prove_images_of_refuted(assignments, *current_domains, branch_domain->v, unsigned(value));

        vector<unsigned> vertices{branch_domain->v}, values{unsigned(value)};
        vertices.insert(vertices.end(), images.vertices->begin(), images.vertices->end());
        values.insert(values.end(), images.values->begin(), images.values->end());

        if (! _skips.empty()) {
            for (auto v : vertices)
                for (auto t : values) {
                    auto i = v * model.target_size + t;
                    ++_skips[i];
                    undo_skips.added.push_back(i);
                }
            return true;
        }

        SVOBitset to_delete{model.target_size, 0};
        for (auto t : values)
            to_delete.set(t);
        vector<bool> in_orbit(model.pattern_size, false);
        for (auto v : vertices) {
            in_orbit[v] = true;
            // Propagation can have given another member of the orbit one of these already.
            if (auto t = assignments.value_of(v); t && to_delete.test(*t)) {
                ++_symmetry_wipeouts;
                return false;
            }
        }

        for (std::size_t i = 0; i < current_domains->size(); ++i) {
            auto & current = (*current_domains)[i];
            if (current.fixed || ! in_orbit[current.v])
                continue;
            auto remaining = current.values;
            remaining.intersect_with_complement(to_delete);
            // what has been refuted for the branching vertex itself stays, as it always does
            if (current.v == branch_domain->v)
                remaining.set(value);
            auto count = unsigned(remaining.count());
            if (count == current.count)
                continue;
            if (current_domains == &domains) {
                domains_after_deletions = Domains(domains);
                current_domains = &domains_after_deletions;
            }
            auto & d = domains_after_deletions[i];
            _symmetry_deletions += d.count - count;
            d.values = remaining;
            d.count = count;
            if (0 == count) {
                ++_symmetry_wipeouts;
                return false;
            }
        }
        return true;
    };

    // Has the branching vertex taking this value been refuted as an image of something at this
    // node? Only target symmetries do that.
    auto branch_domain_index = std::size_t(branch_domain - domains.data());
    auto is_image_of_refuted = [&](int value) -> bool {
        if (! _skips.empty())
            return 0 != _skips[branch_domain->v * model.target_size + unsigned(value)];
        return current_domains != &domains && ! (*current_domains)[branch_domain_index].values.test(value);
    };

    int discrepancy_count = 0;
    bool actually_hit_a_failure = false;

    // With a counting statement: for each footprint, the statement nodes for each child
    // with solutions of that footprint, each the child's newly assigned values and then
    // what lies below the child, with the child's value for the branching vertex.
    std::map<vector<int>, vector<pair<int, int>>> contributions;

    // for each value remaining...
    for (auto f_v = branch_v.begin(), f_end = branch_v.begin() + branch_v_end; f_v != f_end; ++f_v) {
        if (is_image_of_refuted(*f_v)) {
            if (! _skips.empty())
                ++_symmetry_skipped_branches;
            continue;
        }

        if (proof) {
            if (auto hp = model.proofs()) {
                hp->guessing(depth, int(branch_domain->v), int(*f_v));
                // Forward-checking emits what it uses (see propagate_adjacency_constraints), but
                // only follows the undirected argument: otherwise, emit any still-pending
                // supplemental for this antecedent before the propagation.
                if (model.directed())
                    hp->materialise_adjacency_for(int(branch_domain->v), int(*f_v));
            }
        }

        // Each solution below here counts for its images too, until we are finished with this value.
        struct ForgetOnExit
        {
            vector<loooong> & products;
            vector<SharedDecision> & shared;
            std::size_t products_size = products.size(), shared_size = shared.size();
            ~ForgetOnExit()
            {
                products.resize(products_size);
                shared.resize(shared_size);
            }
        } forget_on_exit{_orbit_size_products, _shared_decisions};
        if (using_symmetries && params.count_solutions) {
            images = images_of_refuted(assignments, branch_domain->v, unsigned(*f_v));
            if (! images.vertices->empty() || ! images.values->empty()) {
                loooong size{static_cast<unsigned long>(images.vertices->size() + 1)};
                size *= loooong{static_cast<unsigned long>(images.values->size() + 1)};
                if (! _orbit_size_products.empty())
                    size *= _orbit_size_products.back();
                _orbit_size_products.push_back(std::move(size));

                // can more than one of the vertices take one of the values?
                if (! images.vertices->empty() && (! images.values->empty() || Injectivity::Injective != params.injectivity)) {
                    SharedDecision shared{*images.vertices, SVOBitset{model.target_size, 0}};
                    shared.vertices.push_back(branch_domain->v);
                    shared.values.set(*f_v);
                    for (auto t : *images.values)
                        shared.values.set(t);
                    _shared_decisions.push_back(std::move(shared));
                }
            }
        }

        // modified in-place by appending, we can restore by shrinking
        auto assignments_size = assignments.size();

        // make the assignment
        assignments.decide({branch_domain->v, unsigned(*f_v)}, discrepancy_count, int(branch_v_end));

        // set up new domains
        Domains new_domains = copy_nonfixed_domains_and_make_assignment(*current_domains, branch_domain->v, *f_v);

        // propagate
        ++propagations;
        if (! propagate(false, new_domains, assignments)) {
            note_saved_assignment(assignments, assignments_size);

            // failure? restore assignments and go on to the next thing
            if (proof)
                model.proofs()->propagation_failure(assignments_as_proof_decisions(assignments), int(branch_domain->v), int(*f_v));

            assignments.undo_to(assignments_size);
            actually_hit_a_failure = true;

            if (using_symmetries && f_v + 1 != f_end && ! use_symmetries_of_refuted(*f_v))
                break;
            continue;
        }

        if (proof)
            proof->start_level(depth + 2);

        // recursive search
        auto search_result = restarting_search(assignments, new_domains, nodes, propagations,
            solution_count, depth + 1, restarts_schedule);

        switch (search_result) {
        case SearchResult::Satisfiable:
            return SearchResult::Satisfiable;

        case SearchResult::Aborted:
            return SearchResult::Aborted;

        case SearchResult::SplitTooLarge:
            // the split that catches this restores the assignments
            return SearchResult::SplitTooLarge;

        case SearchResult::Restart:
            // restore assignments before posting nogoods, it's easier
            assignments.undo_to(assignments_size);

            // post nogoods for everything we've done so far
            for (auto l = branch_v.begin(); l != f_v; ++l) {
                assignments.decide({branch_domain->v, unsigned(*l)}, -2, -2);
                post_nogood(assignments);
                assignments.undo_to(assignments_size);
            }

            return SearchResult::Restart;

        case SearchResult::SatisfiableButKeepGoing:
            if (_split_proof) {
                if (proof)
                    proof->back_up_to_level(depth + 1);
                add_contributions(assignments, assignments_size, contributions);
                if (proof)
                    proof->forget_level(depth + 2);
            }
            else if (proof) {
                proof->back_up_to_level(depth + 1);
                proof->incorrect_guess(assignments_as_proof_decisions(assignments), false);
                proof->forget_level(depth + 2);
            }

            // restore assignments
            assignments.undo_to(assignments_size);
            break;

        case SearchResult::Unsatisfiable:
            if (_split_proof) {
                if (proof)
                    proof->back_up_to_level(depth + 1);
                add_contributions(assignments, assignments_size, contributions);
                if (proof)
                    proof->forget_level(depth + 2);
            }
            else if (proof) {
                proof->back_up_to_level(depth + 1);
                proof->incorrect_guess(assignments_as_proof_decisions(assignments), true);
                proof->forget_level(depth + 2);
            }

            // restore assignments
            assignments.undo_to(assignments_size);
            actually_hit_a_failure = true;
            break;
        }

        // Only now is the whole branch known to be refuted, or if we are counting, counted.
        if (using_symmetries && f_v + 1 != f_end && ! use_symmetries_of_refuted(*f_v))
            break;

        ++discrepancy_count;
    }

    // no values remaining, backtrack, or possibly kick off a restart
    if (_split_proof)
        finish_statement_node(assignments, branch_domain->v, contributions);
    else if (proof)
        proof->out_of_guesses(assignments_as_proof_decisions(assignments));

    if (actually_hit_a_failure)
        restarts_schedule.did_a_backtrack();

    if (restarts_schedule.should_restart()) {
        if (proof)
            proof->back_up_to_top();
        post_nogood(assignments);
        return SearchResult::Restart;
    }
    else
        return SearchResult::Unsatisfiable;
}

auto HomomorphismSearcher::worth_splitting(const Domains & domains) -> optional<double>
{
    // This runs at every node, and most nodes are not split, so it is kept cheap: see
    // SplitScreen.
    if (! _split_screen)
        _split_screen = std::make_unique<SplitScreen>(model);
    auto & s = *_split_screen;
    using Word = SplitScreen::Word;
    const unsigned pw = s.pattern_words, tw = s.target_words, bpw = SplitScreen::bits_per_word;

    std::fill(s.unvisited.begin(), s.unvisited.end(), 0);
    unsigned n_unassigned = 0;
    for (auto & d : domains)
        if (! d.fixed) {
            s.unvisited[d.v / bpw] |= Word{1} << (d.v % bpw);
            ++n_unassigned;
        }
    if (n_unassigned < 2)
        return nullopt;

    // Edges in either direction join a component, and so do less than constraints.
    int n_components = 0;
    for (auto & d : domains) {
        if (d.fixed || ! (s.unvisited[d.v / bpw] & (Word{1} << (d.v % bpw))))
            continue;
        s.unvisited[d.v / bpw] &= ~(Word{1} << (d.v % bpw));
        s.component[d.v] = n_components;
        s.todo.push_back(d.v);
        while (! s.todo.empty()) {
            auto v = s.todo.back();
            s.todo.pop_back();
            const Word * row = &s.rows[v * pw];
            for (unsigned w = 0; w < pw; ++w) {
                auto reached = row[w] & s.unvisited[w];
                s.unvisited[w] &= ~reached;
                for (; reached; reached &= reached - 1) {
                    auto u = w * bpw + unsigned(countr_zero(reached));
                    s.component[u] = n_components;
                    s.todo.push_back(u);
                }
            }
        }
        ++n_components;
    }
    if (n_components < 2)
        return nullopt;

    // Every table the combining builds is keyed by footprint, over some of the vertices, so
    // the number of possible footprints bounds them all, and a split with too many is not
    // made. In a footprint, a vertex is at one of its values in the clash set, or at -1, and
    // those values are the ones that a vertex in another component could also take, and
    // those the enclosing table needs, if this split is itself inside a component. Each
    // vertex that could clash at least doubles the number of footprints, so the count can
    // stop early. Local injectivity is refused, so under injectivity every pair of vertices
    // in different components may clash, and otherwise none may.
    //
    // The images that a vertex in another component than v's could take are those in the
    // union of the other components' domains. Every value of v's is in its own component's
    // union, so it is in another's exactly when it is in two components' unions.
    const bool injective = params.injectivity == Injectivity::Injective;
    if (injective) {
        s.images.assign(std::size_t(n_components) * tw, 0);
        for (auto & d : domains)
            if (! d.fixed) {
                const Word * values = d.values.words();
                Word * images = &s.images[std::size_t(s.component[d.v]) * tw];
                for (unsigned w = 0; w < tw; ++w)
                    images[w] |= values[w];
            }
        std::fill(s.in_some.begin(), s.in_some.end(), 0);
        std::fill(s.in_two.begin(), s.in_two.end(), 0);
        for (int c = 0; c < n_components; ++c) {
            const Word * images = &s.images[std::size_t(c) * tw];
            for (unsigned w = 0; w < tw; ++w) {
                s.in_two[w] |= images[w] & s.in_some[w];
                s.in_some[w] |= images[w];
            }
        }
    }

    // With a limit on the tables' sizes, a split with more than that is tried anyway, unless
    // one was abandoned above here and this one is not much smaller.
    const double log_threshold = std::log2(double(*params.split_components));
    const double log_limit = params.split_table_limit ? max(log_threshold, _try_split_up_to) : log_threshold;
    unsigned n_clashing_vertices = 0;
    double log_footprints = 0.0;
    for (auto & d : domains) {
        if (d.fixed)
            continue;
        auto e = _table ? _table->index_of(d.v) : nullopt;
        const Word * values = d.values.words();
        const Word * enclosing = e ? _table->clash_values[*e].words() : nullptr;
        bool clashes = false;
        unsigned n_clash_values = 0;
        for (unsigned w = 0; w < tw; ++w) {
            Word clashing = injective ? values[w] & s.in_two[w] : 0;
            clashes = clashes || clashing;
            n_clash_values += unsigned(popcount(clashing | (enclosing ? enclosing[w] : 0)));
        }
        if (clashes && ++n_clashing_vertices > log_limit)
            return nullopt;
        if (clashes || e) {
            log_footprints += std::log2(double(n_clash_values) + 1.0);
            if (log_footprints > log_limit)
                return nullopt;
        }
    }

    return log_footprints;
}

auto HomomorphismSearcher::split_into_components(
    HomomorphismAssignments & assignments,
    const Domains & domains,
    unsigned branch_v,
    unsigned long long & nodes,
    unsigned long long & propagations,
    loooong & solution_count,
    int depth,
    RestartsSchedule & restarts_schedule) -> optional<SearchResult>
{
    // Every constraint between an assigned and an unassigned vertex has already been
    // propagated into the domains, so what is left is the constraints among the unassigned
    // vertices. Those inside a connected component are the component's own business. Between
    // two components there are no edges or less than constraints, and since induced mappings are
    // refused, the only constraint left is injectivity: two vertices may not share an image. So the
    // solutions below this node are the combinations of one solution per component in which
    // no two such vertices clash, and each component can be searched on its own, keeping only
    // each solution's footprint, which is enough to tell which combinations clash.
    auto log_footprints = worth_splitting(domains);
    if (! log_footprints)
        return nullopt;

    // With a limit on the tables' sizes, a split over the threshold is an attempt: if it
    // turns out too large, this is an ordinary search node after all. Nothing outside the
    // split has changed by then, except for what is taken back when it is abandoned.
    const double log_threshold = std::log2(double(*params.split_components));
    const bool attempt = *log_footprints > log_threshold;
    // What an attempt may cost is whatever is left of the waste allowed, and there is only
    // another once at least half of that is left, so attempts get longer as the search does.
    const auto work_before = work_done(nodes);
    const double waste_allowed = double(params.split_waste_percent) / 100.0 * double(work_before + 10'000'000);
    if (attempt && double(_wasted_work) > waste_allowed / 2) {
        ++_held_back;
        return nullopt;
    }

    // Having failed here, the nodes below have to get at least half way down to the threshold
    // before another attempt, so there are few on any path.
    auto give_up = [&]() -> optional<SearchResult> {
        _try_split_up_to = log_threshold + max(0.0, *log_footprints - log_threshold) / 2;
        return nullopt;
    };

    // From here on the split is made, so what follows can take its time: worth_splitting
    // has already found the components and the vertices that could clash, but cheaply
    // and in its own workspace, which the component searches below would overwrite.
    vector<const HomomorphismDomain *> unassigned;
    SVOBitset unassigned_mask(model.pattern_size, 0);
    for (auto & d : domains)
        if (! d.fixed) {
            unassigned.push_back(&d);
            unassigned_mask.set(d.v);
        }

    // edges in either direction join a component, and so do less than constraints
    vector<int> component(model.pattern_size, -1);
    int n_components = 0;
    SVOBitset unvisited = unassigned_mask;
    vector<unsigned> todo;
    for (auto * d : unassigned) {
        if (! unvisited.test(d->v))
            continue;
        unvisited.reset(d->v);
        component[d->v] = n_components;
        todo.push_back(d->v);
        while (! todo.empty()) {
            auto v = todo.back();
            todo.pop_back();
            auto row = model.pattern_related_row(v);
            row &= unvisited;
            unvisited.intersect_with_complement(row);
            for (auto w : row) {
                component[w] = n_components;
                todo.push_back(w);
            }
        }
        ++n_components;
    }

    // If this split is itself inside a component of an enclosing split, its solutions go to
    // that component's table, which needs the images of some of these vertices too.
    ComponentTable * const enclosing = _table;
    auto enclosing_index = [&](unsigned v) -> optional<unsigned> {
        return enclosing ? enclosing->index_of(v) : nullopt;
    };

    // For each vertex that could clash with a vertex in another component, by index into
    // unassigned, its values that such a partner could also take, which are its part of the
    // clash set, apart from what the enclosing split adds: as in worth_splitting.
    vector<optional<SVOBitset>> clashing(unassigned.size());
    if (params.injectivity == Injectivity::Injective) {
        vector<SVOBitset> component_images(n_components, SVOBitset(model.target_size, 0));
        for (auto * d : unassigned)
            component_images[component[d->v]] |= d->values;
        SVOBitset in_some(model.target_size, 0), in_two(model.target_size, 0);
        for (auto & images : component_images) {
            auto again = images;
            again &= in_some;
            in_two |= again;
            in_some |= images;
        }

        for (unsigned i = 0; i < unassigned.size(); ++i) {
            auto elsewhere = in_two;
            elsewhere &= unassigned[i]->values;
            if (elsewhere.any())
                clashing[i] = move(elsewhere);
        }
    }

    // The pairs of vertices in different components that could take the same image, by index
    // into unassigned: only vertices with values in the clash set can be in one.
    vector<pair<unsigned, unsigned>> clashes;
    for (unsigned i = 0; i < unassigned.size(); ++i)
        if (clashing[i])
            for (unsigned j = i + 1; j < unassigned.size(); ++j)
                if (clashing[j] && component[unassigned[i]->v] != component[unassigned[j]->v]) {
                    auto both = unassigned[i]->values;
                    both &= unassigned[j]->values;
                    if (both.any())
                        clashes.emplace_back(i, j);
                }

    if (attempt)
        ++_tried_splits;

    // With a counting statement, the literal for this split's vertices staying within their
    // domains: the split's result is proved under it, so that a cached result can be used
    // wherever the domains are the same.
    auto domain_assumption = [&](const vector<const HomomorphismDomain *> & which) -> string {
        vector<pair<int, int>> excluded;
        for (auto * d : which)
            for (unsigned t = 0; t < model.target_size; ++t)
                if (! d->values.test(t))
                    excluded.emplace_back(d->v, t);
        return _split_proof->assumption(excluded);
    };

    // Hand a result to the enclosing table, or at the top, to the count. With a counting
    // statement, also hand back the statement's nodes, by footprint over the enclosing table,
    // and derive that the decisions lead to one of them.
    auto deliver = [&](const SplitResult & result) -> SearchResult {
        if (_split_proof) {
            statement_line(assignments, {result.assumption});
            _entries.clear();
        }

        if (result.combined->empty()) {
            if (_split_proof)
                statement_line(assignments, {});
            return SearchResult::Unsatisfiable;
        }

        if (! enclosing) {
            // layout is empty, and so combined has the one entry
            for (auto & count : result.combined->counts)
                solution_count += count;
            if (_split_proof) {
                auto node = result.gates.begin()->second;
                _entries = {{{}, node}};
                statement_line(assignments, {_split_proof->gate(node)});
            }
        }
        else {
            // The enclosing table's vertices are either assigned already, or in layout.
            vector<int> key(enclosing->vertices.size(), -1);
            for (auto & a : assignments)
                if (auto e = enclosing->index_of(a.assignment.pattern_vertex))
                    key[*e] = enclosing->image(*e, int(a.assignment.target_vertex));
            vector<unsigned> layout_to_enclosing;
            for (auto v : result.layout)
                layout_to_enclosing.push_back(*enclosing->index_of(v));
            std::map<vector<int>, vector<pair<vector<int>, int>>> nodes;
            _delivered_entries += result.combined->size();
            for (std::size_t i = 0; i < result.combined->size(); ++i) {
                auto combined_key = result.combined->key(i);
                for (unsigned k = 0; k < result.layout.size(); ++k)
                    key[layout_to_enclosing[k]] = enclosing->image(layout_to_enclosing[k], combined_key[k]);
                add_to_table(key, result.combined->counts[i]);
                if (_split_proof) {
                    auto combined_key_vector = result.combined->key_vector(i);
                    auto gate = result.gates.at(combined_key_vector);
                    nodes[key].emplace_back(move(combined_key_vector), gate);
                }
            }
            if (_split_proof) {
                vector<string> gates;
                for (auto & [k, n] : nodes) {
                    _entries.emplace_back(k, told_apart_disjunction(*_split_proof, n, result.layout));
                    gates.push_back(_split_proof->gate(_entries.back().second));
                }
                statement_line(assignments, gates);
            }
        }

        // only an enclosing table can have grown
        return tables_too_large() ? SearchResult::SplitTooLarge : SearchResult::SatisfiableButKeepGoing;
    };

    auto count_split = [&] {
        ++_splits;
        if (enclosing)
            ++_nested_splits;
    };

    // The result depends only on the unassigned vertices' domains, and on which members of
    // the clash set the enclosing table keeps for each. Everything else about this split,
    // from the components to the order they are combined in, follows from those.
    vector<const HomomorphismDomain *> by_vertex = unassigned;
    std::sort(by_vertex.begin(), by_vertex.end(), [](auto * a, auto * b) { return a->v < b->v; });
    CacheKey split_key;
    split_key.push_back(by_vertex.size());
    for (auto * d : by_vertex) {
        split_key.push_back(d->v);
        append_to_key(split_key, d->values);
    }
    for (auto * d : by_vertex)
        if (auto e = enclosing_index(d->v)) {
            split_key.push_back(d->v);
            append_to_key(split_key, enclosing->clash_values[*e]);
        }

    if (! _split_caches)
        _split_caches = std::make_unique<SplitCaches>();
    if (auto cached = _split_caches->splits.find(split_key); cached != _split_caches->splits.end()) {
        ++_split_caches->split_hits;
        count_split();
        return deliver(cached->second);
    }
    if (attempt && _split_caches->too_large.contains(split_key)) {
        ++_known_too_large;
        return give_up();
    }

    // Under injectivity, vertices that are components on their own, whose images the
    // enclosing table does not need, and that have the same domain, are interchangeable:
    // their solutions are every way of giving them distinct values from that domain that
    // the rest of the split leaves free. Some such free sets, with pairwise disjoint
    // domains, the largest first, are counted that way, in the last combining step, rather
    // than searched and combined one vertex at a time. Even a set of one vertex is worth
    // it for a counting statement, which gets one node for it rather than one per value.
    struct FreeSet
    {
        vector<int> vertices;
        SVOBitset values;
    };
    vector<FreeSet> free_sets;
    vector<bool> in_free_set(n_components, false);
    if (params.injectivity == Injectivity::Injective) {
        vector<unsigned> component_size(n_components, 0);
        for (auto * d : unassigned)
            ++component_size[component[d->v]];
        std::map<vector<unsigned long long>, FreeSet> by_domain;
        for (auto * d : by_vertex)
            if (1 == component_size[component[d->v]] && ! enclosing_index(d->v)) {
                vector<unsigned long long> domain_key(d->values.words(), d->values.words() + d->values.number_of_words());
                by_domain.try_emplace(domain_key, FreeSet{{}, d->values}).first->second.vertices.push_back(d->v);
            }
        vector<FreeSet *> candidates;
        for (auto & [_, free_set] : by_domain)
            candidates.push_back(&free_set);
        std::stable_sort(candidates.begin(), candidates.end(), [](auto * a, auto * b) { return a->vertices.size() > b->vertices.size(); });
        SVOBitset taken(model.target_size, 0);
        for (auto * free_set : candidates) {
            auto overlap = free_set->values;
            overlap &= taken;
            if (overlap.any())
                continue;
            taken |= free_set->values;
            for (auto & v : free_set->vertices)
                in_free_set[component[v]] = true;
            free_sets.push_back(std::move(*free_set));
        }
    }

    // Search the other components, those that look smallest first, so that a component
    // with no solutions is found as early as possible. The free sets come after all of
    // them.
    vector<double> size_estimate(n_components, 0.0);
    for (auto * d : unassigned)
        size_estimate[component[d->v]] += std::log2(double(d->count));
    vector<int> order;
    for (int c = 0; c < n_components; ++c)
        if (! in_free_set[c])
            order.push_back(c);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return size_estimate[a] < size_estimate[b]; });
    // An attempt can be at a split with large components, where counting the solutions of the
    // smallest is a waste if another has none. If so, the variable ordering may well know
    // which, so that one goes first.
    if (attempt)
        std::stable_partition(order.begin(), order.end(), [&](int c) { return c == component[branch_v]; });
    const int n_searched = order.size();
    vector<int> position(n_components, n_searched);
    for (int s = 0; s < n_searched; ++s)
        position[order[s]] = s;

    // For each unassigned vertex, the last position in the order of a component holding a
    // vertex it could clash with.
    vector<int> last_partner(unassigned.size(), -1);
    std::set<pair<unsigned, unsigned>> clashing_vertices;
    for (auto [i, j] : clashes) {
        last_partner[i] = max(last_partner[i], position[component[unassigned[j]->v]]);
        last_partner[j] = max(last_partner[j], position[component[unassigned[i]->v]]);
        clashing_vertices.emplace(unassigned[i]->v, unassigned[j]->v);
        clashing_vertices.emplace(unassigned[j]->v, unassigned[i]->v);
    }

    vector<int> index_in_unassigned(model.pattern_size, -1);
    for (unsigned i = 0; i < unassigned.size(); ++i)
        index_in_unassigned[unassigned[i]->v] = i;

    // Is v's image still needed once the components up to position s have been combined?
    auto needed_after = [&](unsigned v, int s) -> bool {
        return enclosing_index(v) || last_partner[index_in_unassigned[v]] > s;
    };

    SplitResult result;
    if (_split_proof)
        result.assumption = domain_assumption(by_vertex);

    // With a counting statement, for each entry, that its node puts each vertex at a member
    // of the clash set where its footprint says, by unit propagation through the node's
    // definition. The combining needs these to see which pairs of entries clash.
    auto derive_footprints = [&](const FootprintGates & gates, const vector<unsigned> & vertices) {
        if (! _split_proof->proving())
            return;
        vector<std::tuple<int, int, int>> lemmas;
        for (auto * entry : in_key_order(gates)) {
            auto & [key, node] = *entry;
            for (unsigned i = 0; i < key.size(); ++i)
                if (-1 != key[i])
                    lemmas.emplace_back(node, vertices[i], key[i]);
        }
        _split_proof->derive_footprints(lemmas);
    };

    // An entry too large for the caches would empty them, and then be emptied itself before
    // long. That only happens with a limit on the tables' sizes, rather than the threshold's
    // on the footprints.
    auto worth_caching = [&](unsigned long long entry_bytes) {
        return ! params.split_table_limit || entry_bytes <= params.split_cache_limit / 8;
    };

    // Count each component on its own, into its own table, and combine the tables into
    // result, leaving it empty if there are no solutions. With a counting statement, also
    // derive that under the split's assumption, its solutions lie in one of result's nodes.
    enum class Outcome
    {
        Done,
        Aborted,
        TooLarge
    };
    const auto assignments_size = assignments.size();
    const auto nodes_before = nodes, pairs_before = _combining_pairs, entries_before = _table_entries;
    const auto wasted_nodes_before = _wasted_nodes, wasted_pairs_before = _wasted_pairs, wasted_work_before = _wasted_work;
    bool too_many_pairs = false;
    auto work_before_last_component = work_before;
    auto count_and_combine = [&]() -> Outcome {
        vector<ComponentTable> tables(n_searched);
        vector<std::shared_ptr<const FinishedTable>> finished_tables(n_searched);
        vector<FootprintGates> table_gates(n_searched);
        // with a proof, for each table, its assumption and its line, as in ComponentResult
        vector<string> table_assumptions(n_searched);
        vector<long> table_lines(n_searched, 0);
        // Hints that under the split's assumption, which excludes everything the table's
        // excludes, the solutions lie in one of the table's nodes.
        auto table_hints = [&](int s) -> SplitProof::Hints {
            auto hints = _split_proof->follows_assumption_hints(result.assumption, table_assumptions[s]);
            if (! hints || ! table_lines[s])
                return nullopt;
            hints->push_back(to_string(table_lines[s]));
            return hints;
        };
        for (int s = 0; s < n_searched; ++s) {
            int c = order[s];
            auto & table = tables[s];
            work_before_last_component = work_done(nodes);
            Domains component_domains;
            vector<const HomomorphismDomain *> component_vertices;
            for (auto * d : by_vertex)
                if (component[d->v] == c) {
                    component_domains.push_back(*d);
                    component_vertices.push_back(d);
                    if (enclosing_index(d->v) || clashing[index_in_unassigned[d->v]])
                        table.vertices.push_back(d->v);
                }
            for (auto v : table.vertices) {
                SVOBitset clash_values(model.target_size, 0);
                if (auto e = enclosing_index(v))
                    clash_values |= enclosing->clash_values[*e];
                if (auto & mine = clashing[index_in_unassigned[v]])
                    clash_values |= *mine;
                table.clash_values.push_back(clash_values);
            }

            CacheKey component_key;
            component_key.push_back(component_domains.size());
            for (auto & d : component_domains) {
                component_key.push_back(d.v);
                append_to_key(component_key, d.values);
            }
            for (unsigned i = 0; i < table.vertices.size(); ++i) {
                component_key.push_back(table.vertices[i]);
                append_to_key(component_key, table.clash_values[i]);
            }

            if (auto cached = _split_caches->components.find(component_key); cached != _split_caches->components.end()) {
                ++_split_caches->component_hits;
                finished_tables[s] = cached->second.table;
                table_gates[s] = cached->second.gates;
                table_assumptions[s] = cached->second.assumption;
                table_lines[s] = cached->second.line;
                _table_entries += finished_tables[s]->size();
                if (tables_too_large())
                    return Outcome::TooLarge;
            }
            else {
                // The component's search makes its own decisions, under its own assumption,
                // and ends having derived that under it, its solutions lie in one of its
                // nodes. That goes to level 0, with each node's footprint, to be cached.
                ComponentResult searched;
                optional<string> outer_assumption;
                auto outer_base = _decision_base;
                if (_split_proof) {
                    searched.assumption = domain_assumption(component_vertices);
                    if (proof)
                        outer_assumption = proof->set_split_assumption(searched.assumption);
                    _decision_base = assignments.size();
                }

                _table = &table;
                auto search_result = restarting_search(assignments, component_domains, nodes, propagations, solution_count, depth, restarts_schedule);
                _table = enclosing;

                if (_split_proof) {
                    if (proof)
                        proof->set_split_assumption(outer_assumption);
                    _decision_base = outer_base;
                }

                switch (search_result) {
                case SearchResult::Aborted:
                    return Outcome::Aborted;
                case SearchResult::SplitTooLarge:
                    assignments.undo_to(assignments_size);
                    return Outcome::TooLarge;
                case SearchResult::Unsatisfiable:
                case SearchResult::SatisfiableButKeepGoing:
                    break;
                case SearchResult::Satisfiable:
                case SearchResult::Restart:
                    // refused in solve_homomorphism_problem: no enumerate callback, no restarts
                    throw std::logic_error{"split component search did not run to completion"};
                }

                if (_split_proof) {
                    vector<string> conclusion{"~" + searched.assumption};
                    for (auto & [key, node] : _entries) {
                        table_gates[s].emplace(key, node);
                        conclusion.push_back(_split_proof->gate(node));
                    }
                    searched.line = _split_proof->rup(conclusion, true);
                    derive_footprints(table_gates[s], table.vertices);
                    searched.gates = table_gates[s];
                    table_assumptions[s] = searched.assumption;
                    table_lines[s] = searched.line;
                }

                finished_tables[s] = std::make_shared<FinishedTable>(table.vertices.size(), table.counts);
                table.counts = FootprintCounts{};
                if (auto bytes = approximate_bytes(component_key, *finished_tables[s]); worth_caching(bytes)) {
                    searched.table = finished_tables[s];
                    _split_caches->make_room(bytes, params.split_cache_limit);
                    auto where = _split_caches->components.emplace(move(component_key), move(searched)).first;
                    _split_caches->note_inserted(false, where->first, bytes);
                }
            }

            if (finished_tables[s]->empty()) {
                // the split's assumption gives the table's, which says it cannot hold
                if (_split_proof)
                    _split_proof->rup({"~" + result.assumption}, true, table_hints(s));
                return Outcome::Done;
            }
        }

        // Each free set's vertices take distinct values from its domain, less the images of
        // these keys. Whether there are enough values for every free set, and if so, how
        // many ways there are, and with a counting statement, each free set's values.
        auto place_free_sets = [&](std::span<const int> left_key, std::span<const int> right_key, loooong & ways,
                                   vector<vector<int>> * set_values) -> bool {
            ways = loooong{1};
            for (auto & free_set : free_sets) {
                auto values = free_set.values;
                for (auto & t : left_key)
                    if (-1 != t)
                        values.reset(t);
                for (auto & t : right_key)
                    if (-1 != t)
                        values.reset(t);
                auto d = values.count();
                if (set_values)
                    set_values->emplace_back(values.begin(), values.end());
                if (d < free_set.vertices.size())
                    return false;
                ways *= distinct_count(free_set.vertices.size(), d);
            }
            return true;
        };

        // With a counting statement and a proof, for a combined entry and perhaps a pair, that
        // under the split's assumption they lead to the new entry, through their free sets'
        // distinct nodes: each free set's vertices are each at one of their values, because
        // the assumption keeps them in their domains, and the entries' footprints and
        // injectivity keep them off their images; and at most one is at each value, by
        // injectivity. Or that they cannot both hold, because some free set has more
        // vertices than values. Returns the lines, for forgetting.
        //
        // The hints say what the premises do over x: the assumption keeps each vertex in its
        // domain, and each entry's footprint puts its vertices at their images. To reach the
        // new entry's node, up goes the rows of the node for the pair, which is the and of
        // the entries' nodes and the distinct nodes, and of the disjunctions above it.
        auto place_free_sets_proof = [&](vector<string> premises, const vector<vector<int>> & set_values, bool possible,
                                         optional<int> new_node, const SplitProof::Hints & hints, const SplitProof::Hints & up) -> vector<long> {
            if (! possible) {
                // place_free_sets stopped at the free set with too few values, which is the
                // last one it looked at, and that set alone is the contradiction. The sets
                // before it have no distinct nodes for this pair, which was never made, so
                // there are no gates to refer to.
                auto f = set_values.size() - 1;
                return _split_proof->distinct_impossible(premises, free_sets[f].vertices, set_values[f], hints);
            }
            vector<long> lines;
            SplitProof::Hints conclusion_hints = up;
            for (unsigned f = 0; f < set_values.size(); ++f) {
                auto more = _split_proof->distinct_lemmas(premises, free_sets[f].vertices, set_values[f], hints);
                lines.insert(lines.end(), more.begin(), more.end());
                auto distinct = _split_proof->distinct_hints(free_sets[f].vertices, set_values[f]);
                if (conclusion_hints && distinct) {
                    conclusion_hints->insert(conclusion_hints->end(), distinct->begin(), distinct->end());
                    for (auto & l : more)
                        conclusion_hints->push_back(to_string(l));
                }
                else
                    conclusion_hints = nullopt;
            }
            premises.push_back(_split_proof->gate(*new_node));
            lines.push_back(_split_proof->rup(premises, true, conclusion_hints));
            return lines;
        };

        // Hints for the premises of a pair: the split's assumption, and the two entries'
        // footprints.
        auto pair_hints = [&](int left, const vector<unsigned> & left_vertices, std::span<const int> left_key,
                              int right, const vector<unsigned> & right_vertices, std::span<const int> right_key) -> SplitProof::Hints {
            auto hints = _split_proof->assumption_hints(result.assumption);
            auto l = _split_proof->footprint_hints(left, left_vertices, left_key);
            auto r = _split_proof->footprint_hints(right, right_vertices, right_key);
            if (! hints || ! l || ! r)
                return nullopt;
            hints->insert(hints->end(), l->begin(), l->end());
            hints->insert(hints->end(), r->begin(), r->end());
            return hints;
        };

        // Combine the tables one component at a time, keeping in the footprint only the
        // images that a later component could clash with, or that the enclosing table
        // needs. With free sets, the last step places them too, pair by pair, so that its
        // table is keyed only by what the enclosing table needs.
        vector<unsigned> layout;
        auto combined = std::make_shared<const FinishedTable>(0, FootprintCounts{{vector<int>{}, loooong{1}}});
        unsigned long long combined_entries = 0;

        // the images of the left entry being looked at, by which entry that was
        vector<std::size_t> taken_by(model.target_size, 0);
        // with a counting statement, -1 for the empty key's node, which is true
        FootprintGates combined_gates;
        combined_gates.emplace(vector<int>{}, -1);
        optional<long> combined_line;
        for (int s = 0; s < n_searched; ++s) {
            auto & table = tables[s];
            const bool place = s + 1 == n_searched && ! free_sets.empty();
            const int after = place ? n_searched : s;

            // Two entries clash if they have any image in common: vertices in different
            // components that could both take an image are always a clashing pair, under
            // injectivity, and otherwise there are no clashes. So only the positions in
            // clashing pairs need looking at.
            vector<unsigned> compare_left, compare_right;
            for (unsigned a = 0; a < layout.size(); ++a)
                if (std::any_of(table.vertices.begin(), table.vertices.end(), [&](auto v) { return clashing_vertices.contains({layout[a], v}); }))
                    compare_left.push_back(a);
            for (unsigned b = 0; b < table.vertices.size(); ++b)
                if (std::any_of(layout.begin(), layout.end(), [&](auto v) { return clashing_vertices.contains({v, table.vertices[b]}); }))
                    compare_right.push_back(b);
            std::fill(taken_by.begin(), taken_by.end(), 0);

            // where each entry of the new key comes from: the combined key, or the table's
            vector<unsigned> new_layout;
            vector<pair<bool, unsigned>> take;
            for (unsigned a = 0; a < layout.size(); ++a)
                if (needed_after(layout[a], after)) {
                    new_layout.push_back(layout[a]);
                    take.emplace_back(false, a);
                }
            for (unsigned b = 0; b < table.vertices.size(); ++b)
                if (needed_after(table.vertices[b], after)) {
                    new_layout.push_back(table.vertices[b]);
                    take.emplace_back(true, b);
                }

            const auto entries_before_next = _table_entries;

            FootprintCounts next;
            // with a counting statement, the pairs that make up each new entry, and the new
            // entries each combined entry goes into
            std::map<vector<int>, vector<pair<vector<int>, int>>> next_parts;
            std::unordered_map<vector<int>, std::set<vector<int>>, FootprintHash> goes_into;
            // with free sets to place and a proof, each compatible pair, its new entry, its
            // free sets' values, and whether they can be placed
            struct Placed
            {
                vector<int> left_key, right_key;
                vector<int> key;
                vector<vector<int>> values;
                bool possible;
                // the left entry's position, and the pair's among its new entry's parts
                std::size_t left;
                std::size_t part;
            };
            // with a proof, for each new entry's parts, the left entry's position, the pair's
            // node, and whether that is an and of its own, rather than the right entry's node
            std::map<vector<int>, vector<std::tuple<std::size_t, int, bool>>> part_origins;
            vector<Placed> placed;
            vector<int> key(take.size());
            loooong ways;
            vector<vector<int>> set_values;
            unsigned long long pairs_considered = 0;
            auto & right_table = *finished_tables[s];
            for (std::size_t l = 0; l < combined->size(); ++l) {
                auto left_key = combined->key(l);
                auto & left_count = combined->counts[l];
                for (auto a : compare_left)
                    if (-1 != left_key[a])
                        taken_by[left_key[a]] = l + 1;

                for (std::size_t r = 0, next_r; r < right_table.size(); r = next_r) {
                    auto right_key = right_table.key(r);
                    auto & right_count = right_table.counts[r];
                    next_r = r + 1;

                    // the number of footprints bounds this, but the bound can still be large
                    ++_combining_pairs;
                    if (0 == (++pairs_considered % 65536)) {
                        if (params.timeout->should_abort())
                            return Outcome::Aborted;
                        if (out_of_work(nodes))
                            return Outcome::TooLarge;
                    }
                    if (attempt && pairs_considered > params.split_pair_limit) {
                        ++_abandoned_for_pairs;
                        too_many_pairs = true;
                        return Outcome::TooLarge;
                    }

                    // at the first clash, go past every entry that has the same one
                    bool compatible = true;
                    for (auto b : compare_right)
                        if (-1 != right_key[b] && taken_by[right_key[b]] == l + 1) {
                            compatible = false;
                            next_r = right_table.past[r * right_table.width + b];
                            break;
                        }
                    if (! compatible)
                        continue;

                    for (unsigned k = 0; k < take.size(); ++k)
                        key[k] = take[k].first ? right_key[take[k].second] : left_key[take[k].second];

                    set_values.clear();
                    bool possible = ! place || place_free_sets(left_key, right_key, ways, _split_proof ? &set_values : nullptr);
                    if (place && _split_proof && _split_proof->proving())
                        placed.push_back(Placed{combined->key_vector(l), right_table.key_vector(r), key, set_values, possible, l,
                            possible && next_parts.contains(key) ? next_parts[key].size() : 0});
                    if (! possible)
                        continue;

                    auto [where, inserted] = next.try_emplace(key);
                    if (place) {
                        loooong both_counts;
                        both_counts.add_product(left_count, right_count);
                        where->second.add_product(both_counts, ways);
                    }
                    else
                        where->second.add_product(left_count, right_count);

                    if (inserted) {
                        ++_table_entries;
                        if (tables_too_large())
                            return Outcome::TooLarge;
                    }

                    if (_split_proof) {
                        auto both = combined->key_vector(l), right_key_vector = right_table.key_vector(r);
                        auto left = combined_gates.at(both), right = table_gates[s].at(right_key_vector);
                        goes_into[both].insert(key);
                        vector<int> children{right};
                        if (-1 != left)
                            children.push_back(left);
                        for (unsigned f = 0; f < set_values.size(); ++f)
                            children.push_back(_split_proof->distinct(free_sets[f].vertices, set_values[f]));
                        both.insert(both.end(), right_key_vector.begin(), right_key_vector.end());
                        auto node = _split_proof->conjunction(children);
                        next_parts[key].emplace_back(move(both), node);
                        if (_split_proof->proving())
                            part_origins[key].emplace_back(l, node, children.size() > 1);
                    }
                }
            }

            if (_split_proof) {
                // Each new entry's node is the or of its pairs. Then, for each combined entry,
                // that under the assumption it goes into one of its new entries: every
                // pair it is in is one of those, and every pair it is not in clashes, by
                // the two entries' footprints and injectivity. With free sets to place, a
                // pair leads to its new entry, or cannot happen, by a lemma of its own
                // first. Then that the split's solutions so far lie in one of the new
                // entries.
                //
                // With a proof, each of those steps is hinted. Under the assumption, a
                // combined entry's node and none of its new entries' nodes, each right entry's
                // node fails: for a pair, down from the new entry's node through the
                // disjunctions to the pair's node, and its row, or the pair's own lemma when
                // placing free sets; for a clash, by the two footprints and injectivity. Then
                // the table's line, under its own assumption, which the split's gives, is the
                // contradiction.
                const bool hinting = _split_proof->proving();
                vector<vector<string>> left_hints(hinting ? combined->size() : 0);
                std::map<vector<int>, vector<vector<string>>> ups;
                FootprintGates next_gates;
                auto both_vertices = layout;
                both_vertices.insert(both_vertices.end(), table.vertices.begin(), table.vertices.end());
                for (auto & [k, parts] : next_parts) {
                    vector<vector<int>> paths;
                    next_gates.emplace(k, told_apart_disjunction(*_split_proof, parts, both_vertices, hinting ? &paths : nullptr));
                    if (! hinting)
                        continue;
                    auto & origins = part_origins.at(k);
                    auto & up = ups[k];
                    for (unsigned i = 0; i < parts.size(); ++i) {
                        auto & [l, node, is_and] = origins[i];
                        vector<string> rows;
                        for (auto n : paths[i])
                            rows.push_back(to_string(_split_proof->gate_from_children(n)));
                        if (is_and)
                            rows.push_back(to_string(_split_proof->gate_from_children(node)));
                        if (! place)
                            left_hints[l].insert(left_hints[l].end(), rows.begin(), rows.end());
                        up.push_back(move(rows));
                    }
                }
                vector<long> steps;
                for (auto & pair_placed : placed) {
                    auto left = combined_gates.at(pair_placed.left_key), right = table_gates[s].at(pair_placed.right_key);
                    vector<string> premises{"~" + result.assumption, "~" + _split_proof->gate(right)};
                    if (-1 != left)
                        premises.push_back("~" + _split_proof->gate(left));
                    auto hints = pair_hints(left, layout, pair_placed.left_key, right, table.vertices, pair_placed.right_key);
                    SplitProof::Hints up;
                    if (pair_placed.possible)
                        up = ups.at(pair_placed.key).at(pair_placed.part);
                    auto lines = place_free_sets_proof(premises, pair_placed.values, pair_placed.possible,
                        pair_placed.possible ? optional<int>{next_gates.at(pair_placed.key)} : nullopt, hints, up);
                    steps.insert(steps.end(), lines.begin(), lines.end());
                    left_hints[pair_placed.left].push_back(to_string(lines.back()));
                }
                std::unordered_map<vector<int>, std::size_t, FootprintHash> position_of;
                if (hinting)
                    for (std::size_t l = 0; l < combined->size(); ++l)
                        position_of.emplace(combined->key_vector(l), l);
                vector<long> left_lines;
                for (auto * left_entry : in_key_order(combined_gates)) {
                    if (! _split_proof->proving())
                        break;
                    auto & [left_key, left_node] = *left_entry;
                    vector<string> literals{"~" + result.assumption};
                    if (-1 != left_node)
                        literals.push_back("~" + _split_proof->gate(left_node));
                    if (auto g = goes_into.find(left_key); g != goes_into.end())
                        for (auto & k : g->second)
                            literals.push_back(_split_proof->gate(next_gates.at(k)));
                    auto l = position_of.at(left_key);
                    auto hints = table_hints(s);
                    if (hints) {
                        hints->insert(hints->end(), left_hints[l].begin(), left_hints[l].end());
                        std::unordered_map<int, unsigned> at;
                        for (auto a : compare_left)
                            if (-1 != left_key[a])
                                at.emplace(left_key[a], a);
                        for (std::size_t r = 0; r < right_table.size() && hints; ++r) {
                            auto right_key = right_table.key(r);
                            for (auto b : compare_right)
                                if (auto c = at.find(right_key[b]); -1 != right_key[b] && c != at.end()) {
                                    auto clash = _split_proof->clash_hints(left_node, layout[c->second],
                                        table_gates[s].at(right_table.key_vector(r)), table.vertices[b], right_key[b]);
                                    if (clash)
                                        hints->insert(hints->end(), clash->begin(), clash->end());
                                    else
                                        hints = nullopt;
                                    break;
                                }
                        }
                    }
                    left_lines.push_back(_split_proof->rup(literals, true, hints));
                    steps.push_back(left_lines.back());
                }
                vector<string> literals{"~" + result.assumption};
                for (auto * entry : in_key_order(next_gates))
                    literals.push_back(_split_proof->gate(entry->second));
                // each combined entry goes into one of the new entries, and the split's
                // solutions so far are in one of the combined entries
                vector<string> hints;
                for (auto & l : left_lines)
                    hints.push_back(to_string(l));
                if (combined_line)
                    hints.push_back(to_string(*combined_line));
                auto line = _split_proof->rup(literals, true, hints);
                if (combined_line)
                    steps.push_back(*combined_line);
                _split_proof->forget(steps);
                combined_line = line;
                derive_footprints(next_gates, new_layout);
                combined_gates = move(next_gates);
            }

            _most_table_entries = max(_most_table_entries, _table_entries);
            if (next.empty())
                return Outcome::Done;

            // what is left is the new table, without the two that went into it
            _table_entries = entries_before_next + next.size() - combined_entries - right_table.size();
            combined_entries = next.size();
            combined = std::make_shared<const FinishedTable>(new_layout.size(), next);
            finished_tables[s].reset();
            layout = move(new_layout);
        }

        // With nothing searched, the free sets are placed on their own.
        if (! free_sets.empty() && 0 == n_searched) {
            loooong ways;
            vector<vector<int>> set_values;
            bool possible = place_free_sets({}, {}, ways, _split_proof ? &set_values : nullptr);
            if (_split_proof) {
                optional<int> node;
                if (possible) {
                    vector<int> children;
                    for (unsigned f = 0; f < set_values.size(); ++f)
                        children.push_back(_split_proof->distinct(free_sets[f].vertices, set_values[f]));
                    node = _split_proof->conjunction(children);
                }
                if (_split_proof->proving()) {
                    // the last line is what is wanted: that under the assumption, the
                    // node holds, or that the assumption does not
                    SplitProof::Hints up = vector<string>{};
                    if (node && set_values.size() > 1)
                        up->push_back(to_string(_split_proof->gate_from_children(*node)));
                    auto lines = place_free_sets_proof({"~" + result.assumption}, set_values, possible, node,
                        _split_proof->assumption_hints(result.assumption), up);
                    lines.pop_back();
                    _split_proof->forget(lines);
                }
                combined_gates.clear();
                if (node)
                    combined_gates.emplace(vector<int>{}, *node);
            }
            if (! possible)
                return Outcome::Done;
            combined = std::make_shared<const FinishedTable>(0, FootprintCounts{{vector<int>{}, ways}});
        }

        result.layout = move(layout);
        result.combined = move(combined);
        if (_split_proof)
            result.gates = move(combined_gates);
        return Outcome::Done;
    };

    // What an attempt teaches the variable ordering is about a component on its own, which can
    // be a bad guide to the whole, so an abandoned one is to leave nothing behind.
    auto pair_weights = attempt ? _pair_weights : decltype(_pair_weights){};
    auto vertex_weights = attempt ? _vertex_weights : decltype(_vertex_weights){};
    auto total_weights = attempt ? _total_weights : decltype(_total_weights){};
    const auto enclosing_work_limit = _work_limit;
    const auto enclosing_table_limit = _table_limit;
    if (attempt) {
        if (*params.split_table_limit < _table_limit - std::min(_table_limit, _table_entries))
            _table_limit = _table_entries + *params.split_table_limit;
        _work_limit = std::min(_work_limit, double(work_before) + waste_allowed - double(_wasted_work));
    }

    // Any split can be abandoned inside an attempt, since it is under the attempt's limits. The
    // one that every attempt has is on its work: a large enough table limit is none at all.
    const bool could_be_abandoned = _work_limit != std::numeric_limits<double>::infinity();
    const auto inserted_before = _split_caches->inserted.size();
    const auto clears_before = _split_caches->clears;
    if (could_be_abandoned) {
        ++_split_caches->tentative;
        if (_split_proof)
            _split_proof->start_tentative();
        // the root's node starts out at level 0, which nothing wipes
        if (proof)
            proof->start_level(depth + 1);
    }
    auto outcome = count_and_combine();
    if (could_be_abandoned) {
        if (Outcome::TooLarge == outcome) {
            // what the component searches left at this node's level and below mentions
            // what is about to go, and nothing else has been logged there yet
            if (proof) {
                proof->back_up_to_level(depth + 1);
                proof->forget_level(depth + 1);
            }
            if (_split_proof)
                _split_proof->take_back_tentative();
            _split_caches->evict_since(inserted_before, clears_before);
        }
        else if (_split_proof)
            _split_proof->keep_tentative();
        if (0 == --_split_caches->tentative)
            _split_caches->inserted.clear();
    }
    const bool ran_out_of_work = out_of_work(nodes);
    _table_limit = enclosing_table_limit;
    _work_limit = enclosing_work_limit;
    _most_table_entries = max(_most_table_entries, _table_entries);
    const auto entries_used = _table_entries - entries_before;
    _table_entries = entries_before;
    switch (outcome) {
    case Outcome::Aborted:
        return SearchResult::Aborted;

    case Outcome::TooLarge:
        ++_abandoned_splits;
        if (ran_out_of_work)
            ++_abandoned_for_work;
        if (attempt) {
            _pair_weights = move(pair_weights);
            _vertex_weights = move(vertex_weights);
            _total_weights = move(total_weights);
        }
        // all of it, including whatever was already wasted inside it
        _wasted_nodes = wasted_nodes_before + nodes - nodes_before;
        _wasted_pairs = wasted_pairs_before + _combining_pairs - pairs_before;
        _wasted_work = wasted_work_before + work_done(nodes) - work_before;
        // if it was mostly the enclosing splits' tables, this one may be fine elsewhere
        if (attempt && ! ran_out_of_work && (too_many_pairs || entries_used > *params.split_table_limit / 2)) {
            _split_caches->make_room(64 + 8 * split_key.size(), params.split_cache_limit);
            _split_caches->too_large.insert(move(split_key));
        }
        return give_up();

    case Outcome::Done:
        if (attempt) {
            ++_tried_and_made;
            // if a component had no solutions, an ordinary search would have had to find that
            // out too, but not to count the solutions of the components before it
            if (result.combined->empty())
                _wasted_work = wasted_work_before + (work_before_last_component - work_before);
        }
        break;
    }

    count_split();
    if (auto bytes = approximate_bytes(split_key, *result.combined); worth_caching(bytes)) {
        _split_caches->make_room(bytes, params.split_cache_limit);
        auto where = _split_caches->splits.emplace(move(split_key), move(result)).first;
        _split_caches->note_inserted(true, where->first, bytes);
        return deliver(where->second);
    }
    return deliver(result);
}

auto HomomorphismSearcher::degree_sort(
    vector<int> & branch_v,
    unsigned branch_v_end,
    bool reverse) -> void
{
    stable_sort(branch_v.begin(), branch_v.begin() + branch_v_end, [&](int a, int b) -> bool {
        return reverse
            ? model.target_degree(0, a) < model.target_degree(0, b)
            : -model.target_degree(0, a) < -model.target_degree(0, b);
    });
}

auto HomomorphismSearcher::softmax_shuffle(
    vector<int> & branch_v,
    unsigned branch_v_end) -> void
{
    // repeatedly pick a softmax-biased vertex, move it to the front of branch_v,
    // and then only consider items further to the right in the next iteration.

    // Using floating point here turned out to be way too slow. Fortunately the base
    // of softmax doesn't seem to matter, so we use 2 instead of e, and do everything
    // using bit voodoo.
    auto expish = [largest_target_degree = this->model.largest_target_degree()](int degree) {
        constexpr int sufficient_space_for_adding_up = numeric_limits<long long>::digits - 18;
        auto shift = max<int>(degree - largest_target_degree + sufficient_space_for_adding_up, 0);
        return 1ll << shift;
    };

    long long total = 0;
    for (unsigned v = 0; v < branch_v_end; ++v)
        total += expish(model.target_degree(0, branch_v[v]));

    for (unsigned start = 0; start < branch_v_end; ++start) {
        // pick a random number between 1 and total inclusive
        uniform_int_distribution<long long> dist(1, total);
        long long select_score = dist(global_rand);

        // go over the list until we hit the score
        unsigned select_element = start;
        for (; select_element + 1 < branch_v_end; ++select_element) {
            select_score -= expish(model.target_degree(0, branch_v[select_element]));
            if (select_score <= 0)
                break;
        }

        // move to front
        total -= expish(model.target_degree(0, branch_v[select_element]));
        swap(branch_v[select_element], branch_v[start]);
    }
}

auto HomomorphismSearcher::post_nogood(const HomomorphismAssignments & assignments) -> void
{
    if (! might_have_watches(params))
        return;

    Nogood<HomomorphismAssignment> nogood;

    for (auto & a : assignments)
        if (a.is_decision)
            nogood.literals.emplace_back(a.assignment);

    watches.post_nogood(move(nogood));

    if (proof)
        proof->post_restart_nogood(assignments_as_proof_decisions(assignments));
}

auto HomomorphismSearcher::copy_nonfixed_domains_and_make_assignment(
    const Domains & domains,
    unsigned branch_v,
    unsigned f_v) -> Domains
{
    Domains new_domains;
    new_domains.reserve(domains.size());
    for (auto & d : domains) {
        if (d.fixed)
            continue;

        new_domains.push_back(d);
        if (d.v == branch_v) {
            new_domains.back().values.reset();
            new_domains.back().values.set(f_v);
            new_domains.back().count = 1;
        }
    }
    return new_domains;
}

auto HomomorphismSearcher::find_branch_domain(const Domains & domains) -> const HomomorphismDomain *
{
    const HomomorphismDomain * result = nullptr;

    if (! _branch_first_ranks.empty()) {
        unsigned result_rank = not_ranked;
        for (auto & d : domains)
            if (! d.fixed && _branch_first_ranks[d.v] < result_rank) {
                result = &d;
                result_rank = _branch_first_ranks[d.v];
            }
        if (result)
            return result;
    }

    if (params.variable_ordering_heuristic == VariableOrdering::DomWdeg) {
        ++_current_stamp;
        for (auto & d : domains)
            if (! d.fixed)
                _unassigned_stamp[d.v] = _current_stamp;

        double result_score = 0.0;
        for (auto & d : domains)
            if (! d.fixed) {
                // the total weight bounds the weighted degree from above, so if even that
                // cannot beat the best ratio so far, skip summing
                if (result && double(d.count) * result_score > double(result->count) * max(_total_weights[d.v], 1e-9))
                    continue;

                // a vertex in no weighted constraint goes last
                double score = max(weighted_degree(d.v), 1e-9);
                if (! result) {
                    result = &d;
                    result_score = score;
                    continue;
                }
                // d.count / score < result->count / result_score
                double lhs = double(d.count) * result_score, rhs = double(result->count) * score;
                if (lhs < rhs || (lhs == rhs && model.pattern_degree(0, d.v) > model.pattern_degree(0, result->v))) {
                    result = &d;
                    result_score = score;
                }
            }
        return result;
    }

    for (auto & d : domains)
        if (! d.fixed)
            if ((! result) ||
                (d.count < result->count) ||
                (d.count == result->count && model.pattern_degree(0, d.v) > model.pattern_degree(0, result->v)))
                result = &d;
    return result;
}

template <bool directed_, bool has_edge_labels_, bool induced_, bool track_removals_>
auto HomomorphismSearcher::propagate_adjacency_constraints(HomomorphismDomain & d, const HomomorphismAssignment & current_assignment) -> bool
{
    const auto & graph_pairs_to_consider = model.pattern_adjacency_bits(current_assignment.pattern_vertex, d.v);

    // Lazy supplemental proofs: every value this forward-check removes from dom(d.v) has to be
    // false by unit propagation from the branch, since a later nogood or Hall confinement may
    // need it. What makes value c false, once v is assigned to w, is the constraint that if
    // d.v is at c then v is at one of c's neighbours, since v is nowhere else. For a value
    // that the original graph's row removes, that constraint is in the model. So only the
    // values that the supplemental rows then remove need a supplemental, and only the one for
    // (d.v, c) about v. Snapshot dom(d.v) just after the original graph's row; skipped once
    // nothing is left to defer (or with proofs off).
    //
    // That uses that the rows are symmetric, so when directed, take everything for (d.v, c).
    const bool lazy_proof = proof && model.proofs() && model.proofs()->has_pending_supplementals();
    SVOBitset lazy_proof_before;
    if (lazy_proof)
        lazy_proof_before = d.values;

    // Attributing a removal to the graph pair that made it costs a popcount per graph pair,
    // which is why it is a template parameter rather than a runtime flag: measured on a
    // 2-million-node unsatisfiable instance, a perfectly predicted branch here still costs
    // 3.5%. Two things want the attribution -- verbose proof comments and filter-activation
    // recording -- and neither is on in a normal solve, so they share the one instantiation
    // (see _track_removals).
    [[maybe_unused]] unsigned long long remaining = 0;
    if constexpr (track_removals_)
        remaining = d.values.count();

    [[maybe_unused]] const auto track = [&](unsigned g, unsigned long long & activation_counter) {
        if constexpr (track_removals_) {
            auto now = d.values.count();
            if (now != remaining) {
                if (_verbose_proof_comments)
                    model.proofs()->propagated(int(current_assignment.pattern_vertex), int(current_assignment.target_vertex),
                        int(g), remaining - now, int(d.v));
                if (_record_filter_activations)
                    activation_counter += remaining - now;
                remaining = now;
            }
        }
    };

    // Most domains are not adjacent to the newly assigned vertex in any graph pair, so nothing
    // here touches them; remember whether anything did, so that only those get recounted.
    bool restricted = false;
    const auto restrict_to = [&](const SVOBitset & row) {
        d.values &= row;
        restricted = true;
    };
    const auto restrict_away_from = [&](const SVOBitset & row) {
        d.values.intersect_with_complement(row);
        restricted = true;
    };

    if constexpr (! directed_) {
        // for the original graph pair, if we're adjacent...
        if (graph_pairs_to_consider & (1u << 0)) {
            // ...then we can only be mapped to adjacent vertices
            restrict_to(model.target_graph_row(0, current_assignment.target_vertex));
        }
        else {
            if constexpr (induced_) {
                // ...otherwise we can only be mapped to adjacent vertices
                restrict_away_from(model.target_graph_row(0, current_assignment.target_vertex));
            }
        }
    }
    else {
        // both forward and reverse edges to consider
        if (graph_pairs_to_consider & (1u << 0)) {
            // ...then we can only be mapped to adjacent vertices
            restrict_to(model.forward_target_graph_row(current_assignment.target_vertex));
        }
        else {
            if constexpr (induced_) {
                // ...otherwise we can only be mapped to adjacent vertices
                restrict_away_from(model.forward_target_graph_row(current_assignment.target_vertex));
            }
        }

        const auto & reverse_edge_graph_pairs_to_consider = model.pattern_adjacency_bits(d.v, current_assignment.pattern_vertex);

        if (reverse_edge_graph_pairs_to_consider & (1u << 0)) {
            // ...then we can only be mapped to adjacent vertices
            restrict_to(model.reverse_target_graph_row(current_assignment.target_vertex));
        }
        else {
            if constexpr (induced_) {
                // ...otherwise we can only be mapped to adjacent vertices
                restrict_away_from(model.reverse_target_graph_row(current_assignment.target_vertex));
            }
        }
    }

    track(0, _filter_activations.search[0]);

    if constexpr (! directed_)
        if (lazy_proof)
            lazy_proof_before = d.values;

    // and for each remaining graph pair...
    for (unsigned g = 1; g < model.max_graphs; ++g) {
        // if we're adjacent...
        if (graph_pairs_to_consider & (1u << g)) {
            // ...then we can only be mapped to adjacent vertices
            restrict_to(model.target_graph_row(g, current_assignment.target_vertex));
        }

        track(g, _filter_activations.search[g]);
    }

    if constexpr (has_edge_labels_) {
        // if we're adjacent in the original graph, additionally the edge labels need to match up
        if (graph_pairs_to_consider & (1u << 0)) {
            auto want_forward_label = model.pattern_edge_label(current_assignment.pattern_vertex, d.v);
            d.values.reset_if([&](unsigned c) {
                return model.target_edge_label(current_assignment.target_vertex, c) != want_forward_label;
            });
        }

        const auto & reverse_edge_graph_pairs_to_consider = model.pattern_adjacency_bits(d.v, current_assignment.pattern_vertex);
        if (reverse_edge_graph_pairs_to_consider & (1u << 0)) {
            auto want_reverse_label = model.pattern_edge_label(d.v, current_assignment.pattern_vertex);
            d.values.reset_if([&](unsigned c) {
                return model.target_edge_label(c, current_assignment.target_vertex) != want_reverse_label;
            });
        }
    }

    if constexpr (has_edge_labels_ && track_removals_) {
        // no proof comment for this one: the edge-label check has never had one, and the
        // proof's propagated() line is indexed by graph pair, which this is not
        if (_record_filter_activations)
            _filter_activations.search_edge_labels += remaining - d.values.count();
    }

    if (lazy_proof) {
        auto removed = lazy_proof_before;
        removed.intersect_with_complement(d.values); // before & ~after = removed values
        for (auto c : removed) {
            // pattern_vertex_for_proof / target_vertex_for_proof are the identity on the index,
            // so (d.v, c) is already the proof-space (p, t) antecedent.
            if constexpr (directed_)
                model.proofs()->materialise_adjacency_for(int(d.v), int(c));
            else
                model.proofs()->materialise_adjacency_between(int(d.v), int(current_assignment.pattern_vertex), int(c));
        }
    }

    // The edge-label checks only run where a row has already been applied, so this covers them.
    return restricted;
}

auto HomomorphismSearcher::both_in_the_neighbourhood_of_some_vertex(unsigned v, unsigned w) -> bool
{
    // Is there a pattern vertex u with u -> v and u -> w? That is what local injectivity
    // asks about, and it is what the verifier and the proof encoding both mean by it. On an
    // undirected pattern the in-neighbourhood is just the row, so this is unchanged there;
    // on a directed one, intersecting the rows would ask the unrelated question of whether v
    // and w share a successor (issue #96).
    auto i = model.pattern_in_neighbour_row(v);
    i &= model.pattern_in_neighbour_row(w);
    return i.any();
}

auto HomomorphismSearcher::propagate_simple_constraints(Domains & new_domains, const HomomorphismAssignment & current_assignment) -> bool
{
    // propagate for each remaining domain...
    for (auto & d : new_domains) {
        if (d.fixed)
            continue;

        // injectivity, keeping d.count exact: test-and-subtract rather than a branch, because
        // whether the value is present is unpredictable
        const auto remove_assigned_value = [&]() {
            unsigned was_present = d.values.test(current_assignment.target_vertex);
            d.values.reset(current_assignment.target_vertex);
            d.count -= was_present;
        };
        switch (params.injectivity) {
        case Injectivity::Injective:
            remove_assigned_value();
            break;
        case Injectivity::LocallyInjective:
            if (both_in_the_neighbourhood_of_some_vertex(current_assignment.pattern_vertex, d.v))
                remove_assigned_value();
            break;
        case Injectivity::NonInjective:
            break;
        }

        // adjacency
        bool restricted = false;
        if (! model.has_edge_labels()) {
            if (params.induced) {
                if (model.directed()) {
                    if (! _track_removals)
                        restricted = propagate_adjacency_constraints<true, false, true, false>(d, current_assignment);
                    else
                        restricted = propagate_adjacency_constraints<true, false, true, true>(d, current_assignment);
                }
                else {
                    if (! _track_removals)
                        restricted = propagate_adjacency_constraints<false, false, true, false>(d, current_assignment);
                    else
                        restricted = propagate_adjacency_constraints<false, false, true, true>(d, current_assignment);
                }
            }
            else {
                if (model.directed()) {
                    if (! _track_removals)
                        restricted = propagate_adjacency_constraints<true, false, false, false>(d, current_assignment);
                    else
                        restricted = propagate_adjacency_constraints<true, false, false, true>(d, current_assignment);
                }
                else {
                    if (! _track_removals)
                        restricted = propagate_adjacency_constraints<false, false, false, false>(d, current_assignment);
                    else
                        restricted = propagate_adjacency_constraints<false, false, false, true>(d, current_assignment);
                }
            }
        }
        else {
            // edge labels are always directed
            if (params.induced) {
                if (! _track_removals)
                    restricted = propagate_adjacency_constraints<true, true, true, false>(d, current_assignment);
                else
                    restricted = propagate_adjacency_constraints<true, true, true, true>(d, current_assignment);
            }
            else {
                if (! _track_removals)
                    restricted = propagate_adjacency_constraints<true, true, false, false>(d, current_assignment);
                else
                    restricted = propagate_adjacency_constraints<true, true, false, true>(d, current_assignment);
            }
        }

        // adjacency might have removed values
        if (restricted)
            d.count = d.values.count();
        if (0 == d.count) {
            note_adjacency_failure(current_assignment.pattern_vertex, d.v);
            return false;
        }
    }

    return true;
}

auto HomomorphismSearcher::propagate_less_thans(Domains & new_domains) -> bool
{
    vector<int> find_domain(model.pattern_size, -1);

    for (unsigned i = 0, i_end = new_domains.size(); i != i_end; ++i)
        find_domain[new_domains[i].v] = i;

    for (auto & [a, b] : model.pattern_less_thans_in_convenient_order) {
        if (find_domain[a] == -1 || find_domain[b] == -1)
            continue;
        auto & a_domain = new_domains[find_domain[a]];
        auto & b_domain = new_domains[find_domain[b]];

        // first value of b must be at least one after the first possible value of a
        auto first_a = a_domain.values.find_first();
        if (first_a == decltype(a_domain.values)::npos)
            return false;
        auto first_allowed_b = first_a + 1;

        if (first_allowed_b >= model.target_size)
            return false;

        b_domain.values.reset_below(first_allowed_b);

        // b might have shrunk (and detect empty before the next bit to make life easier)
        b_domain.count = b_domain.values.count();
        if (0 == b_domain.count)
            return false;
    }

    for (auto & [a, b] : model.pattern_less_thans_in_convenient_order) {
        if (find_domain[a] == -1 || find_domain[b] == -1)
            continue;
        auto & a_domain = new_domains[find_domain[a]];
        auto & b_domain = new_domains[find_domain[b]];

        // last value of a must be at least one before the last possible value of b
        auto last_b = b_domain.values.find_last();
        if (last_b == 0)
            return false;
        auto last_allowed_a = last_b - 1;

        a_domain.values.reset_above(last_allowed_a);

        // a might have shrunk
        a_domain.count = a_domain.values.count();
        if (0 == a_domain.count)
            return false;
    }

    return true;
}

auto HomomorphismSearcher::propagate_occur_less_thans(
    const optional<HomomorphismAssignment> & current_assignment,
    const HomomorphismAssignments & assignments,
    Domains & new_domains) -> bool
{
    vector<optional<SVOBitset>> occurs(model.target_size);

    auto build_occurs = [&](int p) -> void {
        if (occurs[p])
            return;

        occurs[p] = make_optional<SVOBitset>(model.pattern_size, 0);
        for (auto & d : new_domains)
            if (d.values.test(p))
                occurs[p]->set(d.v);
    };

    for (auto & [a, b] : model.target_occur_less_thans_in_convenient_order) {
        build_occurs(a);
        build_occurs(b);
    }

    for (auto & a : assignments)
        if (occurs[a.assignment.target_vertex])
            occurs[a.assignment.target_vertex]->set(a.assignment.pattern_vertex);

    // propagate lower bounds
    for (auto & [a, b] : model.target_occur_less_thans_in_convenient_order) {
        auto first_a = occurs[a]->find_first();
        if (first_a == SVOBitset::npos) {
            // no occurrence of value a, value b cannot be used either
            occurs[b]->reset();
            for (auto & d : new_domains)
                if (d.values.test(b)) {
                    d.values.reset(b);
                    if (0 == --d.count)
                        return false;
                }
        }
        else {
            // value a first occurs in variable x, value b cannot be used in a variable lower than x
            for (auto & d : new_domains) {
                if (d.v < first_a && d.values.test(b)) {
                    occurs[b]->reset(d.v);
                    d.values.reset(b);
                    if (0 == --d.count)
                        return false;
                }
            }
        }
    }

    // propagate other way: if value b must occur (because it has been assigned) then
    // value a must go before
    if (current_assignment) {
        for (auto & [a, b] : model.target_occur_less_thans_in_convenient_order) {
            if (b != current_assignment->target_vertex)
                continue;

            bool saw_an_a = false;
            for (auto & d : new_domains) {
                if (d.v < current_assignment->pattern_vertex) {
                    // it's before
                    if (d.values.test(a))
                        saw_an_a = true;
                }
                else if (d.v > current_assignment->pattern_vertex) {
                    // comes after, can't use a
                    if (d.values.test(a)) {
                        occurs[a]->reset(d.v);
                        d.values.reset(a);
                        if (0 == --d.count)
                            return false;
                    }
                }
            }

            for (auto & d : assignments)
                if (d.assignment.pattern_vertex < current_assignment->pattern_vertex && a == d.assignment.target_vertex)
                    saw_an_a = true;

            if (! saw_an_a)
                return false;
        }
    }

    return true;
}

auto HomomorphismSearcher::propagate(bool initial, Domains & new_domains, HomomorphismAssignments & assignments) -> bool
{
    // nogoods might be watching things in initial assignments. this is possibly not the
    // best place to put this...
    if (initial && might_have_watches(params)) {
        for (auto & a : assignments) {
            HomomorphismAssignment current_assignment = {a.assignment.pattern_vertex, a.assignment.target_vertex};
            bool wipeout = false;
            watches.propagate(
                current_assignment,
                [&](const HomomorphismAssignment & a) { return ! assignments.contains(a); },
                [&](const HomomorphismAssignment & a) {
                    for (auto & d : new_domains) {
                        if (d.v == a.pattern_vertex) {
                            if (d.values.test(a.target_vertex)) {
                                d.values.reset(a.target_vertex);
                                if (0 == --d.count)
                                    wipeout = true;
                            }
                            break;
                        }
                    }
                });

            if (wipeout)
                return false;
        }
    }

    auto find_unit_domain = [&]() {
        return find_if(new_domains.begin(), new_domains.end(), [](HomomorphismDomain & d) {
            return (! d.fixed) && 1 == d.count;
        });
    };

    bool done_globals_at_least_once = false;

    // whilst we've got a unit domain...
    for (typename Domains::iterator branch_domain = find_unit_domain();
        branch_domain != new_domains.end() || ! done_globals_at_least_once;
        branch_domain = find_unit_domain()) {
        optional<HomomorphismAssignment> current_assignment;
        if (branch_domain != new_domains.end()) {
            // what are we assigning?
            current_assignment = HomomorphismAssignment{branch_domain->v, unsigned(branch_domain->values.find_first())};

            // ok, make the assignment
            branch_domain->fixed = true;
            assignments.propagated(*current_assignment);

            if (proof) {
                if (auto hp = model.proofs()) {
                    hp->unit_propagating(int(current_assignment->pattern_vertex), int(current_assignment->target_vertex));
                    // a forced var->val also forward-checks using its supplemental adjacency.
                    if (model.directed())
                        hp->materialise_adjacency_for(int(current_assignment->pattern_vertex), int(current_assignment->target_vertex));
                }
            }

            // propagate watches
            if (might_have_watches(params)) {
                bool wipeout = false;
                watches.propagate(
                    *current_assignment,
                    [&](const HomomorphismAssignment & a) { return ! assignments.contains(a); },
                    [&](const HomomorphismAssignment & a) {
                        for (auto & d : new_domains) {
                            if (d.fixed)
                                continue;

                            if (d.v == a.pattern_vertex) {
                                if (d.values.test(a.target_vertex)) {
                                    d.values.reset(a.target_vertex);
                                    if (0 == --d.count) {
                                        wipeout = true;
                                        if (! _vertex_weights.empty()) {
                                            bump_vertex_weight(d.v);
                                            bump_vertex_weight(current_assignment->pattern_vertex);
                                        }
                                    }
                                }
                                break;
                            }
                        }
                    });

                if (wipeout)
                    return false;
            }

            // propagate simple all different and adjacency
            if (! propagate_simple_constraints(new_domains, *current_assignment))
                return false;
        }

        // propagate less thans
        if (model.has_less_thans() && ! propagate_less_thans(new_domains))
            return false;
        if (model.has_occur_less_thans() && ! propagate_occur_less_thans(current_assignment, assignments, new_domains))
            return false;

        // propagate all different
        if (params.injectivity == Injectivity::Injective)
            if (! cheap_all_different(model.target_size, new_domains, proof, &model, _vertex_weights.empty() ? nullptr : &_blame)) {
                for (auto v : _blame)
                    bump_vertex_weight(v);
                _blame.clear();
                return false;
            }
        done_globals_at_least_once = true;
    }

    return true;
}

auto HomomorphismSearcher::set_seed(unsigned seed) -> void
{
    global_rand.seed(seed);
}
