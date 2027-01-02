#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_INNARDS_REFUTATION_ORDER_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_INNARDS_REFUTATION_ORDER_HH 1

#include <iosfwd>
#include <string>
#include <vector>

namespace gss::innards
{
    /**
     * The order on assignments that lets a proof exclude the symmetric images of what has been
     * refuted, by dominance: see "Proofs" in dev_docs/symmetry-handling.md. An assignment's rank
     * is the first of a list of refuted cubes that it is in.
     *
     * The order has to be defined before anything else is derived, but the cubes are only known
     * as the search goes. So the steps are first written elsewhere, as if there were no order,
     * and then copied to the finished proof, after the order.
     */
    class RefutationOrder
    {
    private:
        // Each cube's variable names.
        std::vector<std::vector<std::string>> _cubes;

    public:
        /// Add a cube, which is the conjunction of these variables, and has just been refuted.
        /// Returns its number. The first is 1.
        auto add_cube(std::vector<std::string> variables) -> int;

        /// The lines that say that no assignment is in any cube up to this one, given that
        /// this cube's nogood has been derived.
        auto lines_for_refuted(int cube) const -> std::vector<std::string>;

        /// The step that derives this constraint from a cube, where the witness, given as a
        /// VeriPB substitution, takes every assignment that violates it into the cube. This is
        /// not a proof line until it has been through write_proof.
        auto line_for_image(int cube, const std::string & constraint, const std::string & witness) const -> std::string;

        /// Write the order, and then the steps. The steps number constraints as if the order
        /// were not there, and there are this many in the model.
        auto write_proof(std::istream & steps, long model_constraints, std::ostream & proof) const -> void;
    };
}

#endif
