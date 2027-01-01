#include <gss/innards/automorphisms.hh>

// dejavu checks itself with a lot of assertions unless told not to.
#ifndef NDEBUG
#define NDEBUG
#endif
#include <dejavu.h>

#include <algorithm>
#include <mutex>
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

auto gss::innards::is_automorphism(const InputGraph & graph, const Permutation & permutation) -> bool
{
    auto size = unsigned(graph.size());
    if (permutation.size() != size)
        return false;

    vector<bool> hit(size, false);
    for (auto p : permutation) {
        if (p >= size || hit[p])
            return false;
        hit[p] = true;
    }

    for (unsigned v = 0; v < size; ++v)
        if (graph.vertex_label(int(v)) != graph.vertex_label(int(permutation[v])))
            return false;

    // Different edges have different images, so if each edge's image is an edge, then every edge
    // is an image, and so non-edges go to non-edges.
    bool result = true;
    graph.for_each_edge([&](int a, int b, string_view label) {
        if (result) {
            auto pa = int(permutation[a]), pb = int(permutation[b]);
            result = graph.adjacent(pa, pb) && graph.edge_label(pa, pb) == label;
        }
    });
    return result;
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
    dejavu_hook hook = [&](int, const int * p, int, const int *) {
        Permutation generator(p, p + size);
        if (is_automorphism(graph, generator))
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
    _stabilisers(stabilisers),
    _cache_limit(cache_limit),
    _generators(move(generators))
{
    if (Stabilisers::Exact == _stabilisers)
        _group = make_shared<const PermutationGroup>(degree, _generators);
}

auto StabiliserOrbits::stabiliser(vector<unsigned> fixed) -> Group
{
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
    if (_groups.size() >= _cache_limit)
        _groups.clear();
    _groups.emplace(move(key), result);
    return result;
}

auto StabiliserOrbits::stabiliser_generators(const vector<unsigned> & fixed) -> vector<Permutation>
{
    if (Stabilisers::Exact == _stabilisers)
        return stabiliser(fixed)->generators();

    vector<Permutation> result;
    for (auto & g : _generators)
        if (std::all_of(fixed.begin(), fixed.end(), [&](unsigned f) { return g[f] == f; }))
            result.push_back(g);
    return result;
}

auto StabiliserOrbits::orbit(const vector<unsigned> & fixed, unsigned vertex) -> shared_ptr<const Orbit>
{
    if (! _enough_to_fix.empty() && fixed.size() >= _enough_to_fix.size() && std::equal(_enough_to_fix.begin(), _enough_to_fix.end(), fixed.begin()))
        return _nothing;

    pair<vector<unsigned>, unsigned> key{fixed, vertex};
    sort(key.first.begin(), key.first.end());
    if (auto it = _orbits.find(key); it != _orbits.end())
        return it->second;

    auto generators = stabiliser_generators(fixed);
    if (generators.empty()) {
        // Do not put this in the cache: it is quicker to recognise by how the vertices begin.
        _enough_to_fix = fixed;
        while (! _enough_to_fix.empty()) {
            auto fewer = _enough_to_fix;
            fewer.pop_back();
            if (! stabiliser_generators(fewer).empty())
                break;
            _enough_to_fix = move(fewer);
        }
        return _nothing;
    }

    auto result = make_shared<const Orbit>(orbit_with_representatives(generators, vertex));
    if (_orbits.size() >= _cache_limit)
        _orbits.clear();
    _orbits.emplace(move(key), result);
    return result;
}
