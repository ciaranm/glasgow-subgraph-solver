#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_GSS_INNARDS_PATTERN_ORDER_PROOF_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_GSS_INNARDS_PATTERN_ORDER_PROOF_HH 1

#include <gss/innards/automorphisms.hh>
#include <gss/innards/proof-fwd.hh>

#include <string>
#include <vector>

namespace gss::innards
{
    // The constraints that say what an injective mapping is, over some family of assignment
    // variables, each as how a proof cites it: a label if it is in the model, which has to be
    // cited that way, and otherwise a line number.
    struct MappingConstraints
    {
        // By pattern vertex p and target vertex t, the variable for p being at t.
        std::vector<std::vector<std::string>> variables;

        // By pattern vertex, and by target vertex.
        std::vector<std::string> at_least_one_value, at_most_one_value, injectivity;

        // For each t, if p is at t then q is at one of permitted[t].
        struct Implications
        {
            int p, q;
            // For telling apart those with the same p and q. An automorphism keeps this.
            long kind;
            // By t. Empty and null if there is no constraint for it.
            std::vector<std::string> rows;
            std::vector<const std::vector<long> *> permitted;
        };
        std::vector<Implications> implications;
    };

    // One change of variables, that removes the symmetry of one pattern vertex's orbit. Of the
    // orbit, exactly one member is at the lowest value. Move the mapping by the automorphism that
    // takes the vertex to that member, and then it is the vertex itself that is lowest. So
    // mappings correspond to pairs of a mapping where the vertex is lower than the rest of its
    // orbit, and a member of the orbit. This proves that, and goes from the constraints given to
    // the same ones over new variables, along with the new ones that say what is lowest.
    //
    // The constraints have to be all that is in the core, and every automorphism in the orbit has
    // to map them to each other. new_variables are fresh. index_variables are fresh too, one for
    // each member of the orbit with the vertex itself first, and exactly one of them is true.
    // Everything fresh that this uses for itself has unique in its name, and is gone at the end.
    //
    // The new constraints are, for each other member q, Implications that if q is at t then the
    // vertex is below t, and that if the vertex is at t then q is above t, with these kinds.
    // See dev_docs/symmetry-handling.md.
    struct LowestInOrbit
    {
        long below_kind, above_kind;
        // by t, the values below and above it
        std::vector<const std::vector<long> *> below, above;
    };
    auto prove_lowest_in_orbit(Proof & proof, const MappingConstraints & before, const OrbitInChain & orbit,
        std::vector<std::vector<std::string>> new_variables, const std::vector<std::string> & index_variables,
        const LowestInOrbit & lowest, const std::string & unique) -> MappingConstraints;
}

#endif
