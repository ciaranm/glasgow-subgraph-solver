#ifndef GLASGOW_SUBGRAPH_SOLVER_HOMOMORPHISM_HH
#define GLASGOW_SUBGRAPH_SOLVER_HOMOMORPHISM_HH 1

#include <gss/formats/input_graph.hh>
#include <gss/innards/proof-fwd.hh>
#include <gss/loooong.hh>
#include <gss/proof_options.hh>
#include <gss/restarts.hh>
#include <gss/timeout.hh>
#include <gss/value_ordering.hh>
#include <gss/vertex_to_vertex_mapping.hh>

#include <functional>
#include <list>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace gss
{
    enum class Injectivity
    {
        Injective,
        LocallyInjective,
        NonInjective
    };

    /// What to do about a graph's automorphisms: see dev_docs/symmetry-handling.md.
    enum class Symmetries
    {
        /// Nothing.
        Ignore,

        /// When a branch has been refuted, delete its images under those that fix every vertex of
        /// that graph in the decisions so far from the domains, for the rest of the search node.
        Delete,

        /// Likewise, but leave the domains alone, and do not branch on the images.
        Skip,

        /// For the pattern, and counting injective mappings. Before searching, for enough vertices
        /// to fix all the others, say that each is mapped to an earlier target vertex than the
        /// rest of its orbit under those that fix the vertices before it. Every solution
        /// then counts for as many as there are automorphisms. This goes with everything that
        /// less-constraints do, and with splitting into components, and has proofs, through a
        /// counting statement.
        Order
    };

    struct HomomorphismParams
    {
        /// Timeout handler
        std::shared_ptr<Timeout> timeout;

        /// The start time of the algorithm.
        std::chrono::time_point<std::chrono::steady_clock> start_time;

        /// Induced?
        bool induced = false;

        /// Noninjective?
        Injectivity injectivity = Injectivity::Injective;

        /// Enumerate?
        bool count_solutions = false;

        /// Print solutions, for enumerating
        std::function<auto(const VertexToVertexMapping &)->bool> enumerate_callback;

        /// Which value-ordering heuristic?
        ValueOrdering value_ordering_heuristic = ValueOrdering::Biased;

        /// The random seed for the heuristics: the biased (default) and random value orderings.
        /// This is fixed by default, so that running the same thing again gives the same search
        /// tree, other than with threads or timed restarts. Each thread uses a different seed,
        /// counting up from this one. It has nothing to do with sample_seed.
        unsigned heuristic_seed = std::mt19937::default_seed;

        /// Which variable-ordering heuristic?
        VariableOrdering variable_ordering_heuristic = VariableOrdering::Dom;

        /// Try first, for each variable, the value it had in the largest consistent partial
        /// assignment seen so far (Solnon, LAD2025), before the value-ordering heuristic.
        bool value_saving = false;

        /// Branch on these pattern vertices (by name) before any other, in this order, whenever
        /// they are not yet assigned. Only once they all are does the variable-ordering
        /// heuristic get a say.
        std::vector<std::string> branch_first_on;

        /// When branching, on any pattern vertex, try these target vertices (by name) before any
        /// other, in this order. This comes ahead of value saving and the value-ordering
        /// heuristic, which order the rest.
        std::vector<std::string> branch_assigning_first;

        /// Restarts schedule
        std::unique_ptr<RestartsSchedule> restarts_schedule;

        /// Largest size of nogood to store (0 disables nogoods)
        unsigned nogood_size_limit = std::numeric_limits<unsigned>::max();

        /// How many threads to use (1 for sequential, 0 to auto-detect). Must be
        /// used in conjunction with restarts.
        unsigned n_threads = 1;

        /// Do one restart before launching remaining threads?
        bool delay_thread_creation = false;

        /// Trigger restarts using the first thread?
        bool triggered_restarts = false;

        /// Are we allowed to do clique detection?
        bool clique_detection = true;

        /// Use distance 3 filtering?
        bool distance3 = false;

        /// Use k4 filtering?
        bool k4 = false;

        /// Disable all supplemental graphs?
        bool no_supplementals = false;

        /// How many exact path graphs do we have, if we have any?
        int number_of_exact_path_graphs = 4;

        /// Any extra shapes to use, with injectivity and count
        std::list<std::tuple<std::unique_ptr<InputGraph>, bool, int>> extra_shapes;

        /// Are we allowed to do clique size constraints?
        bool clique_size_constraints = false;

        /// If we do clique constraints, do we do them on supplemental graphs too?
        bool clique_size_constraints_on_supplementals = false;

        /// Disable neighbourhood degree sequence processing?
        bool no_nds = false;

        /// Staged solving (S3): run cheap preprocessing (no supplemental graphs, degree but
        /// not NDS, Hall), search within a bounded budget, and only then build the
        /// supplemental graphs + NDS, re-filter, and search unbounded. Sequential only;
        /// under proof it stays valid (supplementals are derived at the level-0 restart
        /// boundary). See dev_docs/preprocessor-refactor.md, Phase 6.
        bool staged = false;

        /// Staged solving: the backtrack budget for the first (cheap) search round, after
        /// which the supplemental graphs are built. A tunable behind a sensible default; the
        /// hidden --staged-first-round-backtracks flag sets it (mainly for testing, to force
        /// the transition on small instances). Only used when staged is true.
        unsigned long long staged_first_round_backtracks = 100;

        /// Proof-emission optimisation: emit only the strongest of a set of nested
        /// supplemental adjacency constraints (a constraint with the same head but a smaller
        /// target set subsumes the wider ones, so the wider ones are redundant). On by
        /// default; the hidden --no-proof-supplemental-subsumption flag turns it off so every
        /// supplemental constraint is emitted, which is useful for studying its effect (e.g.
        /// on proof trimming). Has no effect when proof logging is disabled.
        bool prove_supplemental_subsumption = true;

        /// Record how much each filter actually removed, and report it in the result's
        /// extra stats (see innards/filter_activations.hh). Off by default and off in every
        /// normal solve: it costs a popcount per graph pair in the forward-checking loop.
        /// The option sweep needs it to tell a filter that is correct here from one that did
        /// nothing here; the hidden --record-filter-activations flag exposes it for
        /// diagnosing by hand.
        bool record_filter_activations = false;

        /// Less pattern constraints
        std::list<std::pair<std::string, std::string>> pattern_less_constraints;

        /// Occurs less target constraints
        std::list<std::pair<std::string, std::string>> target_occur_less_constraints;

        /// Assume that each of these pattern vertices is mapped to the given target vertex (both
        /// by name), so that everything the solver then says is about only the mappings that do
        /// so. A proof states each one as an unchecked assertion, so its conclusion is
        /// conditional on them too.
        std::vector<std::pair<std::string, std::string>> assumptions;

        /// Experimental: use the pattern's automorphisms. Not with assumptions or less-constraints.
        /// When counting, this can be Delete, but only for a plain sequential search, without
        /// proof logging, or Order, which is only for counting.
        Symmetries pattern_symmetries = Symmetries::Ignore;

        /// With pattern_symmetries, use all the automorphisms that fix the decided vertices.
        /// Otherwise, use only those generated by the generators that do, which is cheaper.
        bool exact_pattern_stabilisers = true;

        /// The same for the target's automorphisms. If both are used, it has to be in the same way.
        Symmetries target_symmetries = Symmetries::Ignore;

        /// As exact_pattern_stabilisers, but for large targets with many automorphisms, being exact
        /// can take seconds or more, and the timeout does not stop that.
        bool exact_target_stabilisers = false;

        /// Optional proof options
        std::optional<ProofOptions> proof_options;

        /// When counting, split the search wherever the unassigned pattern vertices fall
        /// into two or more components with at most this many possible footprints, which
        /// must be at least 1: count each component on its own, and combine the counts. A
        /// footprint is which members of the clash set, the target vertices that two
        /// components could both use, a component's solution uses. This bounds the size of
        /// every table the combining builds. Counting only, and not with induced mappings,
        /// threads, restarts, less-constraints or an enumerate callback, and with proof
        /// logging only through split_statement; see dev_docs/split-counting.md.
        std::optional<unsigned long long> split_components;

        /// With split_components, roughly how many bytes the caches of split and component
        /// results may hold before they are emptied. Emptying them costs only time. With
        /// split_statement, the table for writing each statement node only once has the same
        /// limit, and emptying it can repeat nodes.
        unsigned long long split_cache_limit = 1ull << 30;

        /// With split_components, which it needs, also try splits over its threshold, and abandon one for an
        /// ordinary search node if the tables it builds, with those of any splits inside it,
        /// hold more than this many entries between them.
        std::optional<unsigned long long> split_table_limit;

        /// With split_table_limit, also abandon a split over the threshold rather than take a
        /// combining step that would look at more than this many pairs of entries.
        unsigned long long split_pair_limit = 1'000'000'000;

        /// With split_table_limit, do not try another split over the threshold while the work
        /// that went into abandoned ones is more than this percentage of all the work done.
        unsigned split_waste_percent = 25;

        /// With split_components, which it needs, write a counting statement (see
        /// dev_docs/counting-statements.md) to this file as the search goes: a compressed
        /// form of the solutions, which count_statement can render.
        /// With proof_options too, prove that the instance is equienumerable with it,
        /// instead of logging each solution. No file is left if there are no solutions, or
        /// if the search does not finish, even if there was one there before.
        std::optional<std::string> split_statement;

        /// When counting, also pick this many different solutions, or all of them if there are
        /// not that many, every choice being equally likely: see
        /// HomomorphismResult::sampled_solutions. This does no extra searching. With
        /// split_components, it needs the counting statement in memory, whether or not
        /// split_statement also writes it to a file. A proof says nothing about the sample.
        std::optional<unsigned long long> sample_solutions;

        /// With sample_solutions, the random seed for picking the sample. The same seed gives the
        /// same sample if the search also goes the same way, which it need not with threads.
        unsigned long long sample_seed = 0;
    };

    struct HomomorphismResult
    {
        /// The mapping, empty if none found.
        VertexToVertexMapping mapping;

        /// Total number of nodes processed (recursive calls).
        unsigned long long nodes = 0;

        /// Number of times propagate called.
        unsigned long long propagations = 0;

        /// Extra stats, to output
        std::list<std::string> extra_stats;

        /// Number of solutions, only if enumerating
        loooong solution_count = 0;

        /// With sample_solutions, the sample, in a random order, so that any part of it is
        /// also a sample. It is empty if the search was not complete, because a sample of
        /// what had been found by then would not be a sample of the solutions.
        std::vector<VertexToVertexMapping> sampled_solutions;

        /// Did we perform a complete search? False if the timeout fired before the search
        /// concluded, even when the search itself then finished: preprocessing that the
        /// timeout cut short may have pruned too much.
        bool complete = false;
    };

    auto solve_homomorphism_problem(
        const InputGraph & pattern,
        const InputGraph & target,
        const HomomorphismParams & params) -> HomomorphismResult;
}

#endif
