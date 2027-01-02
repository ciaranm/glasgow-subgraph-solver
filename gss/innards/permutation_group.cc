#include <gss/innards/permutation_group.hh>

#include <numeric>
#include <stdexcept>
#include <utility>

using namespace gss;
using namespace gss::innards;

using std::mt19937;
using std::pair;
using std::size_t;
using std::uniform_int_distribution;
using std::vector;

namespace
{
    // The same, for changing the base, when we know how large the answer should be.
    constexpr unsigned random_elements_to_give_up = 40;

    auto identity(unsigned degree) -> Permutation
    {
        Permutation result(degree);
        std::iota(result.begin(), result.end(), 0u);
        return result;
    }

    auto inverse(const Permutation & p) -> Permutation
    {
        Permutation result(p.size());
        for (unsigned i = 0; i < p.size(); ++i)
            result[p[i]] = i;
        return result;
    }

    // p becomes p and then q
    auto then(Permutation & p, const Permutation & q) -> void
    {
        for (auto & i : p)
            i = q[i];
    }
}

PermutationGroup::PermutationGroup(unsigned degree) :
    _degree(degree)
{
}

PermutationGroup::PermutationGroup(unsigned degree, const vector<Permutation> & generators, unsigned random_elements_to_be_convinced,
    const vector<unsigned> & base) :
    _degree(degree)
{
    for (auto & b : base)
        for (auto & g : generators)
            if (g.at(b) != b) {
                add_level(b);
                break;
            }
    for (auto & g : generators) {
        if (g.size() != degree)
            throw std::logic_error{"generator has the wrong degree"};
        sift_and_add(g);
    }
    if (trivial())
        return;

    // The product replacement algorithm: keep a list of elements that generate the group, and
    // repeatedly multiply one by another, accumulating the results.
    mt19937 rand;
    vector<Permutation> pool = generators;
    while (pool.size() < 10)
        pool.push_back(pool[pool.size() % generators.size()]);
    auto accumulator = identity(degree);
    uniform_int_distribution<size_t> pick(0, pool.size() - 1);
    auto step = [&] {
        auto i = pick(rand), j = pick(rand);
        if (i == j)
            return;
        auto by = (rand() & 1) ? pool[j] : inverse(pool[j]);
        then(pool[i], by);
        then(accumulator, pool[i]);
    };

    for (unsigned i = 0; i < 5 * pool.size(); ++i)
        step();
    for (unsigned in_a_row = 0; in_a_row < random_elements_to_be_convinced;) {
        step();
        in_a_row = sift_and_add(accumulator) ? 0 : in_a_row + 1;
    }
}

auto PermutationGroup::add_level(unsigned base_point) -> void
{
    _levels.push_back(Level{base_point, {}, {base_point}, vector<int>(_degree, -1), vector<unsigned>(_degree, 0)});
}

auto PermutationGroup::extend_orbit(Level & level) -> void
{
    // Only the newest generator has not been applied to the members there already, but every
    // generator has to be applied to what that finds.
    auto already = level.orbit.size();
    for (size_t o = 0; o < level.orbit.size(); ++o) {
        auto from = level.orbit[o];
        for (size_t g = (o < already ? level.generators.size() - 1 : 0); g < level.generators.size(); ++g) {
            auto to = _generators[level.generators[g]].forward[from];
            if (to != level.base_point && -1 == level.reached_by[to]) {
                level.reached_by[to] = int(level.generators[g]);
                level.reached_from[to] = from;
                level.orbit.push_back(to);
            }
        }
    }
}

auto PermutationGroup::sift_and_add(Permutation p) -> bool
{
    size_t depth = 0;
    for (; depth < _levels.size(); ++depth) {
        auto & level = _levels[depth];
        auto image = p[level.base_point];
        if (image != level.base_point && -1 == level.reached_by[image])
            break;
        while (image != level.base_point) {
            then(p, _generators[level.reached_by[image]].inverse);
            image = level.reached_from[image];
        }
    }

    if (depth == _levels.size()) {
        unsigned moved = 0;
        while (moved < _degree && p[moved] == moved)
            ++moved;
        if (moved == _degree)
            return false;
        add_level(moved);
    }

    // What is left fixes every base point before this depth, so it belongs at each level up to
    // and including this one.
    auto index = unsigned(_generators.size());
    auto p_inverse = inverse(p);
    _generators.push_back(Generator{std::move(p), std::move(p_inverse)});
    for (size_t l = 0; l <= depth; ++l) {
        _levels[l].generators.push_back(index);
        extend_orbit(_levels[l]);
    }
    return true;
}

auto PermutationGroup::complete() -> void
{
    // Schreier's lemma: a level's generators, between coset representatives, give generators for
    // the stabiliser of its base point. So if each of these is in what the levels after it
    // describe, nothing is missing. Something added at one level can only add to what has to be
    // checked there and at the levels before it, and working from the last level, those come next.
    auto representative = [&](const Level & level, unsigned to) {
        vector<int> path;
        for (; to != level.base_point; to = level.reached_from[to])
            path.push_back(level.reached_by[to]);
        auto result = identity(_degree);
        for (auto p = path.rbegin(); p != path.rend(); ++p)
            then(result, _generators[*p].forward);
        return result;
    };

    for (size_t l = _levels.size(); l-- > 0;) {
        for (size_t o = 0; l < _levels.size() && o < _levels[l].orbit.size();) {
            auto from = _levels[l].orbit[o];
            auto to_here = representative(_levels[l], from);
            bool added = false;
            for (size_t g = 0; g < _levels[l].generators.size(); ++g) {
                auto index = _levels[l].generators[g];
                auto to = _generators[index].forward[from];
                // this is how we got there, so it gives the identity
                if (to != _levels[l].base_point && _levels[l].reached_by[to] == int(index) && _levels[l].reached_from[to] == from)
                    continue;
                // The sifting divides by the representative of where this takes the base point.
                auto product = to_here;
                then(product, _generators[index].forward);
                if (sift_and_add(product)) {
                    added = true;
                    break;
                }
            }
            if (added) {
                // Levels after this one may have a new generator, or be new, so start again from
                // the last.
                l = _levels.size() - 1;
                o = 0;
            }
            else
                ++o;
        }
    }
    _known_complete = true;
}

auto PermutationGroup::random_element(mt19937 & rand) const -> Permutation
{
    // Every element is a product of one coset representative from each level, in exactly one
    // way. This gives the inverse of such a product, which is just as uniform, because
    // dividing by a representative is what the structure does directly.
    auto result = identity(_degree);
    for (auto & level : _levels) {
        auto image = level.orbit[uniform_int_distribution<size_t>(0, level.orbit.size() - 1)(rand)];
        while (image != level.base_point) {
            then(result, _generators[level.reached_by[image]].inverse);
            image = level.reached_from[image];
        }
    }
    return result;
}

auto PermutationGroup::from_level(size_t first) const -> PermutationGroup
{
    PermutationGroup result{_degree};
    result._known_complete = _known_complete;
    if (first >= _levels.size())
        return result;

    vector<int> renumbered(_generators.size(), -1);
    for (auto g : _levels[first].generators) {
        renumbered[g] = int(result._generators.size());
        result._generators.push_back(_generators[g]);
    }
    for (size_t l = first; l < _levels.size(); ++l) {
        auto level = _levels[l];
        for (auto & g : level.generators)
            g = unsigned(renumbered[g]);
        for (auto & r : level.reached_by)
            if (-1 != r)
                r = renumbered[r];
        result._levels.push_back(std::move(level));
    }
    return result;
}

auto PermutationGroup::degree() const -> unsigned
{
    return _degree;
}

auto PermutationGroup::trivial() const -> bool
{
    return _levels.empty();
}

auto PermutationGroup::order() const -> loooong
{
    loooong result{1};
    for (auto & level : _levels)
        result *= loooong{static_cast<unsigned long>(level.orbit.size())};
    return result;
}

auto PermutationGroup::approximate_bytes() const -> size_t
{
    auto result = sizeof(*this) + _generators.size() * (sizeof(Generator) + 2 * _degree * sizeof(unsigned));
    for (auto & level : _levels)
        result += sizeof(Level) + (level.generators.size() + level.orbit.size() + 2 * _degree) * sizeof(unsigned);
    return result;
}

auto PermutationGroup::moves(unsigned point) const -> bool
{
    for (auto & g : _generators)
        if (g.forward[point] != point)
            return true;
    return false;
}

auto PermutationGroup::generators() const -> vector<Permutation>
{
    vector<Permutation> result;
    for (auto & g : _generators)
        result.push_back(g.forward);
    return result;
}

auto PermutationGroup::orbits_along_base() const -> vector<pair<unsigned, vector<pair<unsigned, Permutation>>>>
{
    vector<pair<unsigned, vector<pair<unsigned, Permutation>>>> result;
    for (auto & level : _levels) {
        if (1 == level.orbit.size())
            continue;
        // each member was reached from an earlier one
        vector<Permutation> representatives(_degree);
        representatives[level.base_point] = identity(_degree);
        auto & [_, others] = result.emplace_back(level.base_point, vector<pair<unsigned, Permutation>>{});
        for (size_t o = 1; o < level.orbit.size(); ++o) {
            auto member = level.orbit[o];
            representatives[member] = representatives[level.reached_from[member]];
            then(representatives[member], _generators[level.reached_by[member]].forward);
            others.emplace_back(member, representatives[member]);
        }
    }
    return result;
}

auto PermutationGroup::stabiliser(unsigned point) const -> PermutationGroup
{
    if (! moves(point))
        return *this;
    if (_levels[0].base_point == point)
        return from_level(1);

    // Build a structure for the same group with this point first. We know how large it has to
    // be, and have a source of uniformly random elements, so this finishes as soon as it is
    // complete. The limit is for if our own structure is not complete, when our order is wrong. If
    // we know that it is complete, then so is anything of the same order.
    PermutationGroup changed{_degree};
    changed.add_level(point);
    for (auto & g : _generators)
        changed.sift_and_add(g.forward);

    mt19937 rand;
    auto target = order();
    for (unsigned in_a_row = 0; (_known_complete || in_a_row < random_elements_to_give_up) && changed.order() < target;)
        in_a_row = changed.sift_and_add(random_element(rand)) ? 0 : in_a_row + 1;
    changed._known_complete = _known_complete;
    return changed.from_level(1);
}

auto gss::innards::orbit_with_representatives(const vector<Permutation> & generators, unsigned point)
    -> vector<pair<unsigned, Permutation>>
{
    vector<pair<unsigned, Permutation>> result;
    if (generators.empty())
        return result;

    vector<bool> seen(generators[0].size(), false);
    seen[point] = true;
    result.emplace_back(point, identity(unsigned(generators[0].size())));
    for (size_t i = 0; i < result.size(); ++i)
        for (auto & g : generators) {
            auto to = g[result[i].first];
            if (! seen[to]) {
                seen[to] = true;
                auto representative = result[i].second;
                then(representative, g);
                result.emplace_back(to, std::move(representative));
            }
        }
    result.erase(result.begin());
    return result;
}
