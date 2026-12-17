#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_GSS_INNARDS_SAMPLING_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_GSS_INNARDS_SAMPLING_HH 1

#include <gss/loooong.hh>

#include <cstddef>
#include <random>
#include <utility>
#include <vector>

namespace gss::innards
{
    // A seed for when the user does not give one: a different one every time.
    auto random_sampling_seed() -> unsigned long long;

    // Uniform random numbers for sampling. Given the seed, these are the same everywhere,
    // which the standard library's distributions and shuffle are not.
    class SamplingNumbers
    {
    private:
        std::mt19937_64 _rand;

    public:
        explicit SamplingNumbers(unsigned long long seed);

        // Uniformly one of 0 to bound - 1. The bound must be at least one.
        auto below(unsigned long long bound) -> unsigned long long;
        auto below(const loooong & bound) -> loooong;

        // how_many different numbers from 0 to bound - 1, or all of them if there are not
        // that many. Every ordered choice is equally likely.
        auto distinct_below(const loooong & bound, unsigned long long how_many) -> std::vector<loooong>;

        template <typename T_>
        auto shuffle(std::vector<T_> & items) -> void
        {
            for (std::size_t i = items.size(); i > 1; --i)
                if (auto j = below(i); j != i - 1)
                    std::swap(items[i - 1], items[j]);
        }
    };

    // A uniform sample, without replacement, of a stream of unknown length (Vitter 1985,
    // Algorithm R). However long the stream, this only holds the sample.
    template <typename T_>
    class Reservoir
    {
    private:
        SamplingNumbers _numbers;
        unsigned long long _capacity, _seen = 0;
        std::vector<T_> _items;

    public:
        explicit Reservoir(unsigned long long capacity, unsigned long long seed) :
            _numbers(seed),
            _capacity(capacity)
        {
        }

        // The next item of the stream, which make returns. It is only called if the item
        // goes into the sample, at least for now.
        template <typename Make_>
        auto add(const Make_ & make) -> void
        {
            ++_seen;
            if (_items.size() < _capacity)
                _items.push_back(make());
            else if (0 != _capacity)
                if (auto where = _numbers.below(_seen); where < _capacity)
                    _items[where] = make();
        }

        // The sample, in a random order, so that any part of it is a sample too. Call once,
        // last.
        auto take() -> std::vector<T_>
        {
            _numbers.shuffle(_items);
            return std::move(_items);
        }
    };
}

#endif
