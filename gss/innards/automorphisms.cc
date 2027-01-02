#include <gss/innards/automorphisms.hh>

// dejavu checks itself with a lot of assertions unless told not to.
#ifndef NDEBUG
#define NDEBUG
#endif
#include <dejavu.h>

#include <algorithm>
#include <mutex>
#include <numeric>
#include <optional>
#include <string>
#include <tuple>

using namespace gss;
using namespace gss::innards;

using std::make_shared;
using std::map;
using std::move;
using std::mutex;
using std::optional;
using std::pair;
using std::shared_ptr;
using std::string;
using std::string_view;
using std::tuple;
using std::unique_lock;
using std::vector;

namespace
{
    // For checking permutations against a graph, quickly if they move few vertices.
    class AutomorphismChecker
    {
    private:
        // For each vertex, what it is, including any loop, and for each other vertex that it has
        // an edge to or from, what the edges are. Each is a number that stands for the labels.
        vector<int> _vertices;
        vector<vector<pair<unsigned, int>>> _neighbours;
        vector<int> _expected;
        vector<bool> _hit;

    public:
        explicit AutomorphismChecker(const InputGraph & graph) :
            _vertices(graph.size()),
            _neighbours(graph.size()),
            _expected(graph.size(), -1),
            _hit(graph.size())
        {
            using Direction = optional<string>;
            vector<Direction> loops(graph.size());
            map<pair<unsigned, unsigned>, pair<Direction, Direction>> joins;
            graph.for_each_edge([&](int a, int b, string_view label) {
                if (a == b)
                    loops[a] = string{label};
                else {
                    joins[{a, b}].first = string{label};
                    joins[{b, a}].second = string{label};
                }
            });

            map<pair<string, Direction>, int> vertex_kinds;
            for (unsigned v = 0; v < _vertices.size(); ++v)
                _vertices[v] = vertex_kinds.try_emplace(pair{string{graph.vertex_label(int(v))}, loops[v]}, int(vertex_kinds.size())).first->second;
            map<pair<Direction, Direction>, int> join_kinds;
            for (auto & [ends, join] : joins)
                _neighbours[ends.first].emplace_back(ends.second, join_kinds.try_emplace(join, int(join_kinds.size())).first->second);
        }

        auto check(const Permutation & p) -> bool
        {
            if (p.size() != _vertices.size())
                return false;
            _hit.assign(p.size(), false);
            for (auto i : p) {
                if (i >= p.size() || _hit[i])
                    return false;
                _hit[i] = true;
            }

            // What a vertex that moves is joined to has to be what its image is joined to. That
            // covers every pair with an end that moves, and the other pairs stay where they are.
            for (unsigned v = 0; v < p.size(); ++v) {
                if (p[v] == v)
                    continue;
                auto & from = _neighbours[v];
                auto & to = _neighbours[p[v]];
                if (_vertices[v] != _vertices[p[v]] || from.size() != to.size())
                    return false;
                for (auto & [w, kind] : to)
                    _expected[w] = kind;
                bool same = std::all_of(from.begin(), from.end(), [&](const auto & n) { return _expected[p[n.first]] == n.second; });
                for (auto & n : to)
                    _expected[n.first] = -1;
                if (! same)
                    return false;
            }
            return true;
        }
    };
}

auto gss::innards::is_automorphism(const InputGraph & graph, const Permutation & permutation) -> bool
{
    return AutomorphismChecker{graph}.check(permutation);
}

auto gss::innards::automorphism_generators(const InputGraph & graph) -> vector<Permutation>
{
    auto size = unsigned(graph.size());
    vector<Permutation> result;
    if (size < 2)
        return result;

    // dejavu takes undirected, loopless graphs with coloured vertices. So vertex labels and
    // loops go in the colours, and what joins a pair of vertices is the label in each
    // direction, if there is an edge in that direction.
    using Direction = optional<string>;
    vector<Direction> loops(size);
    map<pair<unsigned, unsigned>, pair<Direction, Direction>> joins;
    graph.for_each_edge([&](int a, int b, string_view label) {
        if (a == b)
            loops[a] = string{label};
        else if (a < b)
            joins[{a, b}].first = string{label};
        else
            joins[{b, a}].second = string{label};
    });

    // The first kind of join we see that is the same in both directions becomes an ordinary
    // edge. Any other such join is an extra vertex in the middle of an edge, with a colour that
    // says what it is, and one that differs by direction is two, to say which end is which.
    int next_colour = 0;
    map<tuple<string, Direction>, int> vertex_colours;
    vector<int> colours;
    for (unsigned v = 0; v < size; ++v) {
        auto [it, inserted] = vertex_colours.try_emplace(tuple{string{graph.vertex_label(int(v))}, loops[v]}, next_colour);
        if (inserted)
            ++next_colour;
        colours.push_back(it->second);
    }

    optional<pair<Direction, Direction>> ordinary;
    map<pair<Direction, Direction>, int> join_colours;
    vector<pair<unsigned, unsigned>> edges;
    for (auto & [ends, join] : joins) {
        auto [a, b] = ends;
        auto kind = join;
        if (kind.second < kind.first) {
            std::swap(kind.first, kind.second);
            std::swap(a, b);
        }

        bool symmetric = kind.first == kind.second;
        if (symmetric && ! ordinary)
            ordinary = kind;
        if (symmetric && kind == *ordinary) {
            edges.emplace_back(a, b);
            continue;
        }

        auto [it, inserted] = join_colours.try_emplace(kind, next_colour);
        if (inserted)
            next_colour += symmetric ? 1 : 2;

        auto middle = unsigned(colours.size());
        colours.push_back(it->second);
        edges.emplace_back(a, middle);
        if (! symmetric) {
            colours.push_back(it->second + 1);
            edges.emplace_back(middle, middle + 1);
            ++middle;
        }
        edges.emplace_back(b, middle);
    }

    vector<int> degrees(colours.size(), 0);
    for (auto & [a, b] : edges) {
        ++degrees[a];
        ++degrees[b];
    }

    dejavu::static_graph encoded(int(colours.size()), int(edges.size()));
    for (unsigned v = 0; v < colours.size(); ++v)
        encoded.add_vertex(colours[v], degrees[v]);
    for (auto & [a, b] : edges)
        encoded.add_edge(std::min(a, b), std::max(a, b));

    // Nothing depends on dejavu being right, only on how much it finds.
    AutomorphismChecker checker{graph};
    dejavu_hook hook = [&](int, const int * p, int, const int *) {
        Permutation generator(p, p + size);
        if (checker.check(generator))
            result.push_back(move(generator));
    };

    // dejavu's preprocessor puts a pointer to itself in a global variable.
    static mutex only_one_at_a_time;
    unique_lock<mutex> lock{only_one_at_a_time};
    dejavu::solver solver;
    solver.set_print(false);
    solver.set_pseudo_random();
    solver.set_seed(0);
    solver.automorphisms(&encoded, &hook);

    return result;
}

StabiliserOrbits::StabiliserOrbits(unsigned degree, vector<Permutation> generators, Stabilisers stabilisers, std::size_t cache_limit) :
    _degree(degree),
    _stabilisers(stabilisers),
    _cache_limit(cache_limit)
{
    if (Stabilisers::FixingGenerators != _stabilisers) {
        _generators = move(generators);
        return;
    }

    _moves_by_generator.resize(generators.size());
    _moves_by_vertex.resize(degree);
    _generator_stamps.resize(generators.size(), 0);
    _vertex_stamps.resize(degree, 0);
    for (unsigned g = 0; g < generators.size(); ++g)
        for (unsigned v = 0; v < degree; ++v)
            if (auto to = generators[g].at(v); to != v) {
                _moves_by_generator[g].emplace_back(v, to);
                _moves_by_vertex[v].emplace_back(g, to);
            }
}

auto StabiliserOrbits::reach(const vector<unsigned> & fixed, unsigned vertex) -> vector<Reached>
{
    if (0 == ++_stamp) {
        std::fill(_generator_stamps.begin(), _generator_stamps.end(), 0);
        std::fill(_vertex_stamps.begin(), _vertex_stamps.end(), 0);
        _stamp = 1;
    }

    // mark the generators we cannot use, and the vertices we have seen
    for (auto & f : fixed)
        for (auto & [g, _] : _moves_by_vertex[f])
            _generator_stamps[g] = _stamp;

    vector<Reached> result{{vertex, 0, 0}};
    _vertex_stamps[vertex] = _stamp;
    for (unsigned i = 0; i < result.size(); ++i)
        for (auto & [g, to] : _moves_by_vertex[result[i].vertex])
            if (_generator_stamps[g] != _stamp && _vertex_stamps[to] != _stamp) {
                _vertex_stamps[to] = _stamp;
                result.push_back({to, i, g});
            }
    return result;
}

template <typename Cache_>
auto StabiliserOrbits::make_room(Cache_ & cache, std::size_t & bytes, std::size_t more) -> void
{
    if (bytes + more > _cache_limit) {
        cache.clear();
        bytes = 0;
    }
    bytes += more;
}

auto StabiliserOrbits::stabiliser(vector<unsigned> fixed) -> Group
{
    if (! _group) {
        PermutationGroup group{_degree, _generators};
        if (Stabilisers::CertainlyExact == _stabilisers)
            group.complete();
        _group = make_shared<const PermutationGroup>(std::move(group));
    }
    if (fixed.empty())
        return _group;

    auto key = fixed;
    sort(key.begin(), key.end());
    if (auto it = _groups.find(key); it != _groups.end())
        return it->second;

    auto last = fixed.back();
    fixed.pop_back();
    auto parent = stabiliser(move(fixed));
    if (parent->trivial())
        return parent;

    auto result = parent->moves(last) ? make_shared<const PermutationGroup>(parent->stabiliser(last)) : parent;
    // A group that is the same as its parent's shares it, but is charged for it anyway.
    make_room(_groups, _groups_bytes, result->approximate_bytes() + key.size() * sizeof(unsigned));
    _groups.emplace(move(key), result);
    return result;
}

auto StabiliserOrbits::orbit(const vector<unsigned> & fixed, unsigned vertex) -> shared_ptr<const Orbit>
{
    if (Stabilisers::FixingGenerators == _stabilisers) {
        auto reached = reach(fixed, vertex);
        if (1 == reached.size())
            return _nothing;
        auto result = make_shared<Orbit>();
        for (unsigned i = 1; i < reached.size(); ++i)
            result->push_back(reached[i].vertex);
        return result;
    }

    if (! _enough_to_fix.empty() && fixed.size() >= _enough_to_fix.size() && std::equal(_enough_to_fix.begin(), _enough_to_fix.end(), fixed.begin()))
        return _nothing;

    pair<vector<unsigned>, unsigned> key{fixed, vertex};
    sort(key.first.begin(), key.first.end());
    if (auto it = _orbits.find(key); it != _orbits.end())
        return it->second;

    auto generators = stabiliser(fixed)->generators();
    if (generators.empty()) {
        // Do not put this in the cache: it is quicker to recognise by how the vertices begin.
        _enough_to_fix = fixed;
        while (! _enough_to_fix.empty()) {
            auto fewer = _enough_to_fix;
            fewer.pop_back();
            if (! stabiliser(fewer)->trivial())
                break;
            _enough_to_fix = move(fewer);
        }
        return _nothing;
    }

    auto result = make_shared<Orbit>();
    vector<bool> seen(_degree, false);
    seen[vertex] = true;
    result->push_back(vertex);
    for (std::size_t i = 0; i < result->size(); ++i)
        for (auto & g : generators) {
            auto to = g[(*result)[i]];
            if (! seen[to]) {
                seen[to] = true;
                result->push_back(to);
            }
        }
    result->erase(result->begin());
    make_room(_orbits, _orbits_bytes, (result->size() + key.first.size()) * sizeof(unsigned) + 128);
    _orbits.emplace(move(key), result);
    return result;
}

auto StabiliserOrbits::orbit_with_representatives(const vector<unsigned> & fixed, unsigned vertex) -> vector<pair<unsigned, Permutation>>
{
    if (Stabilisers::FixingGenerators != _stabilisers)
        return gss::innards::orbit_with_representatives(stabiliser(fixed)->generators(), vertex);

    auto reached = reach(fixed, vertex);
    vector<pair<unsigned, Permutation>> result;
    Permutation generator(_degree);
    std::iota(generator.begin(), generator.end(), 0u);
    result.emplace_back(vertex, generator);
    for (unsigned i = 1; i < reached.size(); ++i) {
        auto & moves = _moves_by_generator[reached[i].by];
        for (auto & [v, to] : moves)
            generator[v] = to;
        auto representative = result[reached[i].from].second;
        for (auto & r : representative)
            r = generator[r];
        for (auto & [v, _] : moves)
            generator[v] = v;
        result.emplace_back(reached[i].vertex, move(representative));
    }
    result.erase(result.begin());
    return result;
}

auto gss::innards::orbits_in_stabiliser_chain(const InputGraph & graph) -> vector<OrbitInChain>
{
    vector<OrbitInChain> result;
    auto generators = automorphism_generators(graph);
    if (generators.empty())
        return result;

    vector<unsigned> order(graph.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](unsigned a, unsigned b) { return graph.degree(int(a)) > graph.degree(int(b)); });

    PermutationGroup group(unsigned(graph.size()), generators, 40, order);
    for (auto & [vertex, others] : group.orbits_along_base())
        result.push_back(OrbitInChain{vertex, move(others)});
    return result;
}
