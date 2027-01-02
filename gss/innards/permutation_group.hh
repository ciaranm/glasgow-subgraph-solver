#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_INNARDS_PERMUTATION_GROUP_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_INNARDS_PERMUTATION_GROUP_HH 1

#include <gss/loooong.hh>

#include <cstddef>
#include <random>
#include <utility>
#include <vector>

namespace gss::innards
{
    /// A permutation of 0 to n - 1, taking i to the ith entry.
    using Permutation = std::vector<unsigned>;

    /**
     * A group of permutations, given by generators, held as a base and strong generating set
     * (a Schreier-Sims structure).
     *
     * The structure is built from random elements, so it can, with a very small probability,
     * be incomplete: a stabiliser can be too small. It cannot be wrong in any other way. Every
     * permutation that comes out is a product of generators and their inverses, and one that
     * comes from a stabiliser does fix what it should. That is enough when deciding, where
     * missing some symmetries is harmless, but not when counting: see
     * dev_docs/symmetry-handling.md. For that, call complete(), after which this and every
     * stabiliser that comes from it is certain to be everything. The randomness is seeded, so the
     * same generators always give the same structure.
     */
    class PermutationGroup
    {
    private:
        struct Generator
        {
            Permutation forward, inverse;
        };

        // The elements fixing the base points of all the levels before this one, and how to
        // take this level's base point to everything in its orbit under them: each member of
        // the orbit other than the base point is some generator applied to an earlier member.
        struct Level
        {
            unsigned base_point;
            std::vector<unsigned> generators;
            std::vector<unsigned> orbit;
            std::vector<int> reached_by;
            std::vector<unsigned> reached_from;
        };

        unsigned _degree;
        std::vector<Generator> _generators;
        std::vector<Level> _levels;
        bool _known_complete = false;

        explicit PermutationGroup(unsigned degree);

        auto add_level(unsigned base_point) -> void;
        auto extend_orbit(Level & level) -> void;

        // Divide this by coset representatives, for as long as it is in the group according to
        // the structure, and then if anything is left of it, add that. Was there anything?
        auto sift_and_add(Permutation p) -> bool;

        auto random_element(std::mt19937 & rand) const -> Permutation;

        // Everything from this level on, which is the stabiliser of the base points before it.
        auto from_level(std::size_t level) const -> PermutationGroup;

    public:
        /// Stop adding random elements once this many in a row were there already. If that is not
        /// everything, it is at most half of the group, so for elements chosen uniformly this is
        /// wrong with probability at most one in 2^this.
        /// The base starts with these points, if there are any.
        PermutationGroup(unsigned degree, const std::vector<Permutation> & generators, unsigned random_elements_to_be_convinced = 40,
            const std::vector<unsigned> & base = {});

        /// Check that nothing is missing, without relying on anything random, and add whatever is.
        /// This can take much longer than making the structure did.
        auto complete() -> void;

        /// How many points do we act on?
        auto degree() const -> unsigned;

        /// Is the identity the only element?
        auto trivial() const -> bool;

        auto order() const -> loooong;

        /// Roughly how much memory this takes.
        auto approximate_bytes() const -> std::size_t;

        /// Does any element move this point?
        auto moves(unsigned point) const -> bool;

        /// Generators for the group, not necessarily those it was made from.
        auto generators() const -> std::vector<Permutation>;

        /// For each base point in turn, the rest of its orbit under elements that fix those before
        /// it, with one of those for each that takes the base point there. Those with nothing else in
        /// their orbit are left out. The elements used for each generate a subgroup of what those for
        /// the one before do, even if the structure is not complete.
        auto orbits_along_base() const -> std::vector<std::pair<unsigned, std::vector<std::pair<unsigned, Permutation>>>>;

        /// The subgroup of elements that fix this point.
        auto stabiliser(unsigned point) const -> PermutationGroup;
    };

    /// Every point that some product of these generators takes this point to, other than itself,
    /// with such a product for each.
    auto orbit_with_representatives(const std::vector<Permutation> & generators, unsigned point)
        -> std::vector<std::pair<unsigned, Permutation>>;
}

#endif
