#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_PROOF_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_PROOF_HH 1

#include <gss/innards/proof-fwd.hh>
#include <gss/loooong.hh>
#include <gss/proof_options.hh>

#include <exception>
#include <functional>
#include <iosfwd>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace gss::innards
{
    class ProofError : public std::exception
    {
    private:
        std::string _message;

    public:
        ProofError(const std::string & message) noexcept;

        virtual auto what() const noexcept -> const char *;
    };

    using NamedVertex = std::pair<int, std::string>;

    /**
     * An inconsistent triple of colour classes found by the branching-set filter:
     * there is no triangle with one vertex in each of {filtered_vertex}, class1 and
     * class2, so the three of them contribute two rather than three to a colour bound.
     *
     * The sets beyond the two classes are the ones the cutting planes derivation needs,
     * and are easier to compute where the graph lives than to recover here.
     * independent_set is (class1 u class2) n N(filtered_vertex), which the triple
     * condition makes an independent set; non_neighbours is the rest of the two classes.
     */
    struct CliqueConflict
    {
        int filtered_vertex;
        std::vector<int> class1, class2;
        std::vector<int> independent_set;
        std::vector<int> non_neighbours;
    };

    class Proof
    {
    private:
        struct Imp;
        std::unique_ptr<Imp> _imp;

    public:
        explicit Proof(const ProofOptions &);
        Proof(Proof &&);
        ~Proof();
        auto operator=(Proof &&) -> Proof &;

        Proof(const Proof &) = delete;
        auto operator=(const Proof &) -> Proof & = delete;

        auto super_extra_verbose() const -> bool;

        // model-writing functions
        auto create_cp_variable(int pattern_vertex, int target_size,
            const std::function<auto(int)->std::string> & pattern_name,
            const std::function<auto(int)->std::string> & target_name) -> void;

        auto create_injectivity_constraints(int pattern_size, int target_size,
            const std::function<auto(int)->std::string> & target_name) -> void;

        auto create_forbidden_assignment_constraint(int p, int t) -> void;
        auto start_adjacency_constraints_for(int p, int t) -> void;
        auto create_adjacency_constraint(const NamedVertex & p, const NamedVertex & q, const NamedVertex & t,
            const std::vector<int> & u, bool induced) -> void;

        // Generic low-level proof-emission primitives, so the homomorphism-specific
        // derivations can live in the solver-proofs middle layer and emit through here
        // rather than reaching into Proof's innards. emit_proof_line writes a constraint
        // line (appending the newline), bumps the proof-line counter, and returns the new
        // line's number; emit_proof_directive writes a non-constraint line (a comment, a
        // setlvl/wiplvl, a `del id`) with no counter change; current_proof_line is the
        // most recent line's number, for building a citation. variable_name is the proof
        // variable for assigning pattern vertex p to target vertex t.
        auto emit_proof_line(const std::string & line) -> long;
        auto emit_proof_directive(const std::string & line) -> void;
        [[nodiscard]] auto current_proof_line() const -> long;
        // The currently active proof level (0 at the root, depth+2 during search). The
        // middle layer uses this to scratch one level above the search when materialising a
        // supplemental derivation mid-search (wiplvl wipes every level >= its argument).
        [[nodiscard]] auto active_level() const -> int;
        // Emit a `wiplvl l`, dropping any pending checked-deletion bookkeeping for levels
        // it wipes. Every wiplvl must go through here: a constraint a wiplvl has removed
        // must not be named by a later `del id`, which VeriPB rejects as a double
        // deletion. Prefer this over emit_proof_directive("wiplvl ...").
        auto wipe_level(int l) -> void;
        [[nodiscard]] auto variable_name(int p, int t) const -> const std::string &;
        // The same labels in model order, for the derivations that sum over every pattern
        // vertex or every target value (the pattern-bigger-than-target Hall violator).
        [[nodiscard]] auto at_least_one_value_labels() const -> const std::map<long, std::string> &;
        [[nodiscard]] auto injectivity_labels() const -> const std::map<long, std::string> &;

        // The OPB-model analogues: emit_model_constraint writes a constraint into the model
        // (bumping the constraint count); emit_model_comment writes a `*` comment line.
        auto emit_model_constraint(const std::string & line) -> void;
        auto emit_model_comment(const std::string & line) -> void;

        // Read accessors for the model constraint labels the homomorphism derivations cite:
        // the injectivity constraint on target t, its local-injectivity analogue on (pattern
        // p, target t), and the at-most-one / at-least-one-value constraints on pattern vertex
        // p. Plus the generic dedup cache (keyed by a constraint's text) the supplemental
        // derivations use to reuse an identical line's label instead of re-deriving it.
        [[nodiscard]] auto injectivity_label(int t) const -> const std::string &;
        [[nodiscard]] auto at_most_one_value_label(int p) const -> const std::string &;
        [[nodiscard]] auto at_least_one_value_label(int p) const -> const std::string &;
        [[nodiscard]] auto cached_proof_line(const std::string & key) const -> std::optional<std::string>;
        auto cache_proof_line(const std::string & key, const std::string & label) -> void;

        // Declare a projected (preserved) set, listing exactly the assignment
        // variables, so the proof's solution count is in terms of the high-level
        // mapping rather than any auxiliary encoding variables. Must be called
        // after all create_cp_variable calls but before finalise_model.
        auto emit_preserved_assignment_variables() -> void;

        // Call this before finalise_model if symmetric images of refuted assignments will be
        // excluded. Nogoods then stay out of the core, since an image of one does not follow from
        // what is there, so this is not for counting. The proof is only written when it is
        // finished (see RefutationOrder), and until then its steps are in a file next to it.
        auto allow_images() -> void;

        auto finalise_model() -> void;

        // The nogood for these decisions was the last thing to be derived, and images of it are
        // about to be excluded. Returns a number for it.
        auto refuted(const std::vector<std::pair<int, int>> & decisions) -> int;

        // Exclude the image of something refuted, as the nogood for the images of its decisions.
        // The permutations are of the pattern and the target vertices, and have to preserve the
        // model. Either can be null, for the identity.
        auto exclude_image(int refuted, const std::vector<std::pair<int, int>> & decisions,
            const std::vector<unsigned> * pattern_permutation, const std::vector<unsigned> * target_permutation) -> void;

        // Writes a checked deletion that opens a subproof, "del ... : : subproof". VeriPB
        // gives the subproof's negated goal the next constraint number, which this returns,
        // so that later line numbers stay right.
        auto begin_deletion_subproof(const std::string & deletion) -> long;

        // The same for a line that opens a subproof of a new constraint, "... : subproof". Close it
        // with end_subproof_with_result, which returns the new constraint's number.
        auto begin_subproof(const std::string & line) -> long;
        auto end_subproof_with_result() -> long;

        // From here on, these are the assignment variables (without the x), and what says that an
        // assignment is an injective mapping, by pattern vertex and by target vertex. Everything
        // above that gives a name or a label now gives these instead.
        auto change_assignment_variables(const std::vector<std::vector<std::string>> & names, const std::vector<std::string> & at_least_one_value,
            const std::vector<std::string> & at_most_one_value, const std::vector<std::string> & injectivity) -> void;

        // Run f with the proof at level 0, so that what it emits survives the search's
        // backtracking, and then go back to the active level.
        auto at_level_zero(const std::function<void()> & f) -> void;
        // A search that splits into components runs each component's search under an
        // assumption of its own (see SplitProof). assumption_suffix() is " 1 ~<assumption>",
        // to append to a line that holds only under it, or "" when there is none.
        [[nodiscard]] auto assumption_suffix() const -> std::string;

        // Sets the assumption that assumption_suffix() negates. Returns the assumption
        // this replaces, so that it can be put back.
        auto set_split_assumption(std::optional<std::string>) -> std::optional<std::string>;

        // when we're done
        auto finish_unsat_proof() -> void;
        auto finish_sat_proof() -> void;
        auto finish_unknown_proof() -> void;
        auto finish_optimisation_proof(int size) -> void;

        // Conclude a counting / enumeration proof: ENUMERATION_COMPLETE if the
        // whole search space was exhausted, otherwise ENUMERATION_PARTIAL.
        auto finish_enumeration_proof(const loooong & number_of_solutions, bool complete) -> void;

        // top of search failures

        // branch logging
        auto root_propagation_failed() -> void;
        // guessing keeps its NamedVertex form for the clique and common-subgraph solvers;
        // the homomorphism solver logs its branches through HomomorphismProofs instead,
        // over plain indices. post_solution deliberately stays here for every solver: it
        // emits solx at level 0 and owns the proof-level bookkeeping that goes with it.
        auto guessing(int depth, const NamedVertex & branch_v, const NamedVertex & val) -> void;
        auto incorrect_guess(const std::vector<std::pair<int, int>> & decisions, bool was_failure) -> void;
        auto out_of_guesses(const std::vector<std::pair<int, int>> & decisions) -> void;

        // proof levels
        auto start_level(int level) -> void;
        auto back_up_to_level(int level) -> void;
        auto forget_level(int level) -> void;
        auto back_up_to_top() -> void;
        auto post_restart_nogood(const std::vector<std::pair<int, int>> & decisions) -> void;

        // cliques
        auto create_binary_variable(int vertex,
            const std::function<auto(int)->std::string> & name) -> void;
        auto create_objective(int n, std::optional<int> d) -> void;
        auto create_non_edge_constraint(const NamedVertex & p, const NamedVertex & q) -> void;
        auto backtrack_from_binary_variables(const std::vector<int> &) -> void;
        auto colour_bound(const std::vector<std::vector<int>> &) -> void;
        auto colour_bound(const std::vector<std::vector<int>> &, const std::vector<CliqueConflict> &) -> void;

        // clique for hom
        auto prepare_hom_clique_proof(const NamedVertex & p,
            const NamedVertex & t,
            unsigned size) -> void;

        auto start_hom_clique_proof(const NamedVertex & p,
            std::vector<NamedVertex> && p_clique_neighbourhood,
            const NamedVertex & t,
            std::map<int, NamedVertex> && t_clique_neighbourhood) -> void;

        auto finish_hom_clique_proof(const NamedVertex & p, const NamedVertex & t, unsigned size) -> void;

        auto add_hom_clique_non_edge(
            const NamedVertex & filter_p,
            const NamedVertex & filter_t,
            const std::vector<NamedVertex> & p_clique,
            const NamedVertex & t,
            const NamedVertex & u) -> void;

        // common subgraphs
        auto create_null_decision_bound(int p, int t, std::optional<int> d) -> void;
        auto mcs_bound(
            const std::vector<std::pair<std::set<int>, std::set<int>>> & partitions) -> void;
        auto create_connected_constraints(int p, int t, const std::function<auto(int, int)->bool> & adj) -> void;

        // common subgraph to clique
        auto has_clique_model() const -> bool;
        auto create_clique_encoding(const std::vector<std::pair<int, int>> &, const std::vector<std::pair<int, int>> &) -> void;
        auto create_clique_nonedge(int v, int w) -> void;
        auto not_connected_in_underlying_graph(const std::vector<int> &, int) -> void;

        // pattern-is-a-clique to clique: the clique solver runs over one binary variable per
        // target vertex ("some pattern vertex maps here"), which the homomorphism layer has
        // already introduced and tied to the assignment variables, together with the objective
        // line it derived. The non-edge clauses are not in the model, so they are derived on
        // first use, through non_edge, at the top level; non_edge returns the new line's
        // label.
        auto create_clique_encoding_for_hom(const std::vector<std::string> & variable_names, long objective_line,
            std::function<auto(int, int)->std::string> non_edge) -> void;
        [[nodiscard]] auto has_lazy_non_edges() const -> bool;
        // The clique solver is about to branch on v, leaving every vertex of non_neighbours
        // out of the child's candidates: the backtrack from that child is a RUP that needs
        // each of those non-edges, so make sure they exist.
        auto clique_branching_on(int v, const std::vector<int> & non_neighbours) -> void;
        // Derive each of these non-edges that is not there yet (a no-op unless they are lazy).
        auto ensure_non_edges(const std::vector<std::pair<int, int>> & pairs) -> void;

        // enumeration
        auto post_solution(const std::vector<std::pair<NamedVertex, NamedVertex>> & decisions) -> void;
        auto post_solution(const std::vector<int> & solution) -> void;

        // optimisation
        auto new_incumbent(const std::vector<std::pair<int, bool>> & solution) -> void;
        auto new_incumbent(const std::vector<std::tuple<NamedVertex, NamedVertex, bool>> & solution) -> void;

        // super extra verbose
    };
}

#endif
