#include <gss/innards/sampling.hh>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <set>

using namespace gss;
using namespace gss::innards;

using std::set;
using std::uint32_t;
using std::vector;

auto gss::innards::random_sampling_seed() -> unsigned long long
{
    // random_device gives 32 bits at a time
    std::random_device device;
    unsigned long long high = device(), low = device();
    return (high << 32) | (low & 0xffffffff);
}

SamplingNumbers::SamplingNumbers(unsigned long long seed) :
    _rand(seed)
{
}

auto SamplingNumbers::below(unsigned long long bound) -> unsigned long long
{
    // Numbers past the last whole multiple of the bound would make the small remainders
    // likelier, so draw again instead. There are 2^64 mod bound of them.
    const auto most = std::numeric_limits<unsigned long long>::max();
    const auto left_over = (most % bound + 1) % bound;
    while (true) {
        unsigned long long result = _rand();
        if (result <= most - left_over)
            return result % bound;
    }
}

auto SamplingNumbers::below(const loooong & bound) -> loooong
{
    // As many random bits as bound - 1 has, until they come to less than the bound, which is
    // at least every other time.
    loooong most = bound - loooong{1};
    auto bits = most == loooong{0} ? 0 : mpz_sizeinbase(most.raw(), 2);
    vector<uint32_t> words((bits + 31) / 32);
    loooong result;
    do {
        for (auto & w : words)
            w = uint32_t(_rand() >> 32);
        if (bits % 32)
            words.back() >>= 32 - bits % 32;
        mpz_import(result.raw(), words.size(), -1, sizeof(uint32_t), 0, 0, words.data());
    } while (result >= bound);
    return result;
}

auto SamplingNumbers::distinct_below(const loooong & bound, unsigned long long how_many) -> vector<loooong>
{
    // Floyd's algorithm: every set of this many numbers is equally likely, and it takes one
    // random number for each, however close to all of them that is.
    loooong wanted;
    mpz_import(wanted.raw(), 1, -1, sizeof(how_many), 0, 0, &how_many);
    auto next = std::max(bound - wanted, loooong{0});

    set<loooong> chosen;
    vector<loooong> result;
    for (; next < bound; ++next) {
        auto candidate = below(next + loooong{1});
        if (! chosen.insert(candidate).second) {
            candidate = next;
            chosen.insert(candidate);
        }
        result.push_back(candidate);
    }
    shuffle(result);
    return result;
}
