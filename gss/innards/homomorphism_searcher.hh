#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_HOMOMORPHISM_SEARCHER_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_HOMOMORPHISM_SEARCHER_HH 1

#include <gss/homomorphism.hh>
#include <gss/innards/automorphisms.hh>
#include <gss/innards/filter_activations.hh>
#include <gss/innards/homomorphism_assignments.hh>
#include <gss/innards/homomorphism_domain.hh>
#include <gss/innards/homomorphism_model.hh>
#include <gss/innards/homomorphism_traits.hh>
#include <gss/innards/watches.hh>
#include <gss/loooong.hh>

#include <chrono>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <random>

namespace gss::innards
{
    enum class SearchResult
    {
        Aborted,
        Unsatisfiable,
        Satisfiable,
        SatisfiableButKeepGoing,
        Restart,
        // Inside a split's component, the tables have outgrown HomomorphismParams::split_table_limit.
        // The split whose component it is catches this, and abandons itself.
        SplitTooLarge
    };

    template <typename EntryType_>
    struct HomomorphismAssignmentWatchTable
    {
        unsigned target_size;
        std::vector<EntryType_> data;

        EntryType_ & operator[](HomomorphismAssignment x)
        {
            return data[target_size * x.pattern_vertex + x.target_vertex];
        }
    };

    using DuplicateSolutionFilterer = const std::function<auto(const HomomorphismAssignments &)->bool>;

    struct ComponentTable;
    struct SplitCaches;
    struct SplitScreen;
    class SplitProof;

    // With a counting statement (see SplitProof), what a search node hands back to its
    // parent: for each footprint of the solutions below it (empty when not inside a split's
    // component), the statement node they lie in, over the vertices unassigned at the node,
    // or -1 if there are none of those and the node is a solution.
    using StatementEntries = std::vector<std::pair<std::vector<int>, int>>;

    class HomomorphismSearcher
    {
    private:
        using Domains = std::vector<HomomorphismDomain>;

        const HomomorphismModel & model;
        const HomomorphismParams & params;
        const DuplicateSolutionFilterer _duplicate_solution_filterer;

        const std::shared_ptr<Proof> proof;

        std::mt19937 global_rand;

        // Filter-activation accounting (see filter_activations.hh), and whether anything at
        // all wants to know which graph pair removed which value: verbose proof comments do,
        // and so does activation recording. Neither is on in a normal solve, and attributing
        // a removal costs a popcount per graph pair, so this selects the instantiation of
        // propagate_adjacency_constraints() that does the attributing rather than being
        // tested inside its loop.
        const bool _record_filter_activations, _verbose_proof_comments, _track_removals;
        FilterActivations _filter_activations;

        // dom/wdeg: for each pattern vertex, the weighted pairs it is in (a pair weight is
        // shared between both ends and kept in step), and a per-vertex weight for failures
        // that are not one pair's doing (all-different, injectivity, nogoods).
        std::vector<std::vector<std::pair<unsigned, double>>> _pair_weights;
        std::vector<double> _vertex_weights;
        std::vector<double> _total_weights; // vertex weight plus every pair weight, assigned or not
        std::vector<unsigned> _blame;
        std::vector<unsigned> _unassigned_stamp;
        unsigned _current_stamp = 0;

        // value saving: the largest consistent partial assignment seen so far
        std::vector<int> _saved_values;
        std::size_t _saved_size = 0;

        // Where each pattern vertex comes in branch_first_on, and each target vertex in
        // branch_assigning_first, or not_ranked. Empty if there is no such list.
        static constexpr unsigned not_ranked = std::numeric_limits<unsigned>::max();
        std::vector<unsigned> _branch_first_ranks, _assign_first_ranks;

        // With symmetries, those of each graph, if there are any. When skipping, for each pattern vertex and
        // then each target vertex, how many of the search nodes we are in say not to branch on
        // that.
        std::unique_ptr<StabiliserOrbits> _pattern_orbits, _target_orbits;
        std::vector<unsigned> _skips, _decided_vertices, _decided_values;
        unsigned long long _symmetry_deletions = 0, _symmetry_wipeouts = 0, _symmetry_skipped_branches = 0;
        std::chrono::nanoseconds _symmetry_orbits_time{0};

        // The other members of the orbits of a branching vertex, and of the value it has just been
        // refuted for, under the automorphisms that fix what is in the decisions. Every one of the
        // vertices taking any one of the values is refuted too.
        struct SymmetricImages
        {
            std::shared_ptr<const StabiliserOrbits::Orbit> vertices, values;
        };
        auto images_of_refuted(const HomomorphismAssignments & assignments, unsigned branch_v, unsigned value) -> SymmetricImages;

        // When counting with symmetries, each solution found stands for several. It counts as the
        // product, over the decisions it was found under, of the sizes of the two orbits, divided
        // by how many vertices of the one it sends to values in the other (see "Counting" in
        // dev_docs/symmetry-handling.md). The products of the sizes so far, where they change, are
        // kept here, along with what is needed for the divisors that might not be one.
        struct SharedDecision
        {
            std::vector<unsigned> vertices;
            SVOBitset values;
        };
        std::vector<loooong> _orbit_size_products;
        std::vector<SharedDecision> _shared_decisions;
        std::map<loooong, loooong> _counts_by_divisor;
        unsigned long long _symmetric_solutions_found = 0, _symmetric_solutions_divided = 0;

        auto count_symmetric_solutions(const HomomorphismAssignments & assignments, loooong & solution_count) -> void;

        // Derive that, for the images that were just found.
        auto prove_images_of_refuted(const HomomorphismAssignments & assignments, const Domains & domains,
            unsigned branch_v, unsigned value) -> void;

        auto bump_pair_weight(unsigned v, unsigned w) -> void;
        auto bump_vertex_weight(unsigned v) -> void;
        auto note_adjacency_failure(unsigned assigned, unsigned wiped) -> void;
        auto note_saved_assignment(const HomomorphismAssignments & assignments, std::size_t size) -> void;
        auto weighted_degree(unsigned v) const -> double;

        // While one component of a split is being searched, its solutions go into this table
        // rather than into the solution count (see split_into_components). Null otherwise.
        ComponentTable * _table = nullptr;
        unsigned long long _splits = 0, _nested_splits = 0;

        // Whether search nodes may split, when splitting is asked for. Staging turns it off
        // for its first round, which then counts solutions without splitting, against the
        // round's budget, and gives up when that runs out (see set_splitting).
        bool _splitting = false;

        // When splitting, search nodes whose last unassigned vertex was counted directly.
        unsigned long long _last_vertices = 0;
        std::unique_ptr<SplitCaches> _split_caches;

        // With split_table_limit: the entries in the tables of every split under way, and the
        // log of the number of footprints that a split must now have at most to be tried. The
        // latter comes down below a search node whose split was abandoned, and goes back up on
        // leaving it.
        unsigned long long _table_entries = 0;
        double _try_split_up_to = std::numeric_limits<double>::infinity();

        // Likewise, for working out whether abandoned splits are costing too much, and to
        // report: pairs looked at in combining, and what went into abandoned splits.
        unsigned long long _combining_pairs = 0, _delivered_entries = 0, _wasted_work = 0, _abandoned_for_work = 0;
        unsigned long long _tried_splits = 0, _tried_and_made = 0, _abandoned_splits = 0, _abandoned_for_pairs = 0, _known_too_large = 0,
                           _held_back = 0, _wasted_nodes = 0, _wasted_pairs = 0, _most_table_entries = 0;

        // Add to the table, and whether the tables are still within their limit.
        auto add_to_table(const std::vector<int> & key, const loooong & count) -> void;
        auto tables_too_large() const -> bool;

        // A rough measure of everything done so far that does not depend on the clock, and
        // what it may get to before the attempt at a split under way has to be abandoned.
        auto work_done(unsigned long long nodes) const -> unsigned long long;
        auto out_of_work(unsigned long long nodes) const -> bool;
        double _work_limit = std::numeric_limits<double>::infinity();

        // Likewise, for the entries in the tables. A split under the threshold that is not
        // inside an attempt has no limit, since the threshold already bounds its tables.
        unsigned long long _table_limit = std::numeric_limits<unsigned long long>::max();

        // With a counting statement: what the last search node returned, and where the
        // decisions of the component search under way begin in the assignments, so that its
        // lines mention only its own decisions and its assumption.
        SplitProof * _split_proof = nullptr;
        StatementEntries _entries;
        std::size_t _decision_base = 0;

        // "rup", the negated decisions, the assumption's negation if there is one, these
        // literals, at the current level.
        auto statement_line(const HomomorphismAssignments & assignments, const std::vector<std::string> & literals) -> long;

        // After a child of a search node has returned, with the child's assignments still
        // made: add its statement nodes to the node's, by footprint, and derive that the
        // child's decision leads to one of them.
        auto add_contributions(const HomomorphismAssignments & assignments, std::size_t assignments_size,
            std::map<std::vector<int>, std::vector<std::pair<int, int>>> & contributions) -> void;

        // With a counting statement, once all of a search node's children have returned:
        // the node's entries, one per footprint, each the or of its children's contributions
        // told apart by the branching vertex, and the line deriving that the decisions lead to
        // one of them.
        auto finish_statement_node(const HomomorphismAssignments & assignments, unsigned branch_v,
            const std::map<std::vector<int>, std::vector<std::pair<int, int>>> & contributions) -> void;

        // With a table, the footprint of the current assignments.
        auto footprint(const HomomorphismAssignments & assignments) const -> std::vector<int>;

        // When splitting, a search node with only one vertex left unassigned: every value in
        // its domain is a solution, so count them without a search node for each.
        auto count_last_vertex(HomomorphismAssignments & assignments, const HomomorphismDomain & last,
            loooong & solution_count) -> SearchResult;

        // When splitting, whether the unassigned vertices fall into two or more components
        // and the split is not too large to make (see split_into_components). If so, the log
        // of its number of possible footprints.
        auto worth_splitting(const Domains & domains) -> std::optional<double>;
        std::unique_ptr<SplitScreen> _split_screen;

        auto split_into_components(
            HomomorphismAssignments & assignments,
            const Domains & domains,
            unsigned branch_v,
            unsigned long long & nodes,
            unsigned long long & propagations,
            loooong & solution_count,
            int depth,
            RestartsSchedule & restarts_schedule) -> std::optional<SearchResult>;

        auto assignments_as_proof_decisions(const HomomorphismAssignments & assignments) const -> std::vector<std::pair<int, int>>;

        auto solution_in_proof_form(const HomomorphismAssignments & assignments) const -> std::vector<std::pair<NamedVertex, NamedVertex>>;

        // Filters d.values by adjacency to the new assignment. Leaves d.count alone, and returns
        // whether it touched d.values at all, which is when the caller needs to recount.
        template <bool directed_, bool has_edge_labels_, bool induced_, bool track_removals_>
        auto propagate_adjacency_constraints(HomomorphismDomain & d, const HomomorphismAssignment & current_assignment) -> bool;

        auto both_in_the_neighbourhood_of_some_vertex(unsigned v, unsigned w) -> bool;

        auto propagate_simple_constraints(Domains & new_domains, const HomomorphismAssignment & current_assignment) -> bool;

        auto propagate_less_thans(Domains & new_domains) -> bool;

        auto propagate_occur_less_thans(const std::optional<HomomorphismAssignment> &, const HomomorphismAssignments &, Domains & new_domains) -> bool;

        auto find_branch_domain(const Domains & domains) -> const HomomorphismDomain *;

        auto copy_nonfixed_domains_and_make_assignment(
            const Domains & domains,
            unsigned branch_v,
            unsigned f_v) -> Domains;

        auto post_nogood(
            const HomomorphismAssignments & assignments) -> void;

        auto softmax_shuffle(
            std::vector<int> & branch_v,
            unsigned branch_v_end) -> void;

        auto degree_sort(
            std::vector<int> & branch_v,
            unsigned branch_v_end,
            bool reverse) -> void;

    public:
        HomomorphismSearcher(const HomomorphismModel & m, const HomomorphismParams & p,
            const DuplicateSolutionFilterer &, const std::shared_ptr<Proof> &,
            Watches<HomomorphismAssignment, HomomorphismAssignmentWatchTable> & watches);
        ~HomomorphismSearcher();

        static auto expand_to_full_result(const HomomorphismAssignments & assignments, VertexToVertexMapping & mapping) -> void;

        auto propagate(bool initial, Domains & new_domains, HomomorphismAssignments & assignments) -> bool;

        auto restarting_search(
            HomomorphismAssignments & assignments,
            const Domains & domains,
            unsigned long long & nodes,
            unsigned long long & propagations,
            loooong & solution_count,
            int depth,
            RestartsSchedule & restarts_schedule) -> SearchResult;

        auto save_result(const HomomorphismAssignments & assignments, HomomorphismResult & result) -> void;

        // Append this searcher's filter-activation counts, if it was recording any.
        auto add_extra_stats(std::list<std::string> & stats) const -> void;

        /// When counting with symmetries, add what was not a whole number for each solution, once
        /// the search is over. If that was complete, then the total is whole.
        auto finish_counting_symmetric_solutions(loooong & solution_count, bool complete) -> void;

        auto set_seed(unsigned seed) -> void;

        // Build a counting statement as the search goes, and prove it, instead of logging each
        // solution. After a complete search, statement_entries() is the root's.
        auto set_split_proof(SplitProof *) -> void;

        // With splitting asked for, whether to split now. While it is off, the search does
        // not split, and counts each solution as a backtrack against the round's schedule,
        // returning Restart, without counting or logging the solution, if that runs out.
        // That is staging's first round. A restart from it records no nogoods (splitting
        // never does), and the caller takes back what it counted and wrote (with
        // forget_statement_entries, and SplitProof's tentative work), so the second round,
        // which splits, searches the whole tree from the start.
        auto set_splitting(bool) -> void;
        auto statement_entries() const -> const StatementEntries &;
        auto forget_statement_entries() -> void;

        // The nogood store is owned by the carried SolveState (sequential path) or
        // by a per-thread vector (threaded path), not by the searcher, so that
        // nogoods can persist across staged search rounds independently of any one
        // searcher's lifetime.
        Watches<HomomorphismAssignment, HomomorphismAssignmentWatchTable> & watches;
    };
}

#endif
