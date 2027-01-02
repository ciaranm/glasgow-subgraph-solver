#include <gss/clique.hh>
#include <gss/configuration.hh>
#include <gss/counting_statement_sample.hh>
#include <gss/homomorphism.hh>
#include <gss/innards/graph_traits.hh>
#include <gss/innards/homomorphism_domain.hh>
#include <gss/innards/homomorphism_model.hh>
#include <gss/innards/homomorphism_proofs.hh>
#include <gss/innards/homomorphism_searcher.hh>
#include <gss/innards/homomorphism_traits.hh>
#include <gss/innards/proof.hh>
#include <gss/innards/sampling.hh>
#include <gss/innards/solve_state.hh>
#include <gss/innards/split_proof.hh>
#include <gss/innards/thread_utils.hh>

#include <algorithm>
#include <atomic>
#include <barrier>
#include <condition_variable>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <string_view>
#include <thread>
#include <unordered_set>
#include <utility>

#include <gss/utils/hashing_utils.hh>

using namespace gss;
using namespace gss::innards;

using std::atomic;
using std::barrier;
using std::function;
using std::make_optional;
using std::make_shared;
using std::make_unique;
using std::map;
using std::move;
using std::mutex;
using std::optional;
using std::pair;
using std::shared_ptr;
using std::size_t;
using std::sort;
using std::string;
using std::string_view;
using std::thread;
using std::to_string;
using std::unique_lock;
using std::unique_ptr;
using std::unordered_set;
using std::vector;

using std::chrono::duration_cast;
using std::chrono::milliseconds;
using std::chrono::steady_clock;
using std::chrono::operator""ms;

namespace
{
    // A result is complete only if the timeout had not fired by the time the search
    // concluded. The search notices the timeout and stops, but the preprocessing does not
    // always: the extra-shape builders and the clique-size filter run child searches under
    // the same timeout, and a child search cut short leaves the target with too few
    // relations, so a refutation reached from them is not one.
    //
    // This is asked where the search concludes, before its data is freed, and not by
    // the caller afterwards. Freeing the search's data can take long enough that the
    // timeout fires in the meantime, and the search had not been cut short by it.
    auto keep_complete_only_if_in_time(const HomomorphismParams & params, HomomorphismResult & result) -> void
    {
        if (params.timeout->aborted())
            result.complete = false;
    }

    using SolutionReservoir = Reservoir<VertexToVertexMapping>;

    struct HomomorphismSolver
    {
        using Domains = vector<HomomorphismDomain>;

        SolveState & state;
        const HomomorphismModel & model;
        const HomomorphismParams & params;
        const std::shared_ptr<Proof> proof;

        HomomorphismSolver(SolveState & s, const HomomorphismParams & p,
            const std::shared_ptr<Proof> & r) :
            state(s),
            model(*s.model),
            params(p),
            proof(r)
        {
        }
    };

    struct SequentialSolver : HomomorphismSolver
    {
        using HomomorphismSolver::HomomorphismSolver;

        // With a counting statement: the statement to build as the search goes, and once
        // the search has found solutions, its root.
        SplitProof * split_proof = nullptr;
        optional<int> statement_root;

        // With a sample to take, other than from a counting statement, where it goes.
        SolutionReservoir * reservoir = nullptr;

        auto solve() -> HomomorphismResult
        {
            HomomorphismResult result;

            // domains (carried in the shared solve state). Under staging, Stage 1 filters
            // only on the original graph (supplementals are not built yet) and skips NDS.
            Domains & domains = state.domains;
            domains = Domains(model.pattern_size, HomomorphismDomain{model.target_size});
            if (! model.initialise_domains(domains, params.staged)) {
                result.complete = true;
                keep_complete_only_if_in_time(params, result);
                if (params.staged)
                    result.extra_stats.emplace_back("staged_rounds = 1");
                model.add_extra_stats(result.extra_stats);
                return result;
            }

            // assignments
            HomomorphismAssignments assignments{model.pattern_size};

            // start search timer
            auto search_start_time = steady_clock::now();

            // do the search
            bool done = false;
            unsigned number_of_restarts = 0;

            // this is asked once about each solution that is counted
            auto sample = [&](const HomomorphismAssignments & a) -> bool {
                if (reservoir)
                    reservoir->add([&] {
                        VertexToVertexMapping v;
                        HomomorphismSearcher::expand_to_full_result(a, v);
                        return v;
                    });
                return true;
            };
            HomomorphismSearcher searcher(model, params, sample, proof, state.watches);
            if (split_proof)
                searcher.set_split_proof(split_proof);

            // Staging: Stage 1 searches under a small fixed backtrack-budget schedule; at its
            // first restart we build the supplemental graphs (deriving them at the level-0
            // restart boundary, when proving), tighten the domains, and switch to the user's
            // schedule for Stage 2. Nogoods accumulated in Stage 1 persist in state.watches
            // across the transition. If Stage 1 concludes first, no supplementals are built.
            bool staging = params.staged;
            // Under splitting, Stage 1 does not split, and counts its solutions against its
            // budget (see HomomorphismSearcher::set_splitting). What it counted, and what it
            // wrote of the statement and its proof, is tentative: kept if it concludes, and
            // taken back if it restarts. Stage 2 splits.
            searcher.set_splitting(! staging);
            unique_ptr<RestartsSchedule> stage1_schedule;
            if (staging)
                stage1_schedule = make_unique<GeometricRestartsSchedule>(double(params.staged_first_round_backtracks), 1.0);
            RestartsSchedule * active_schedule = staging ? stage1_schedule.get() : params.restarts_schedule.get();

            while (! done) {
                ++number_of_restarts;

                // start watching new nogoods
                done = searcher.watches.apply_new_nogoods(
                    [&](const HomomorphismAssignment & assignment) {
                        for (auto & d : domains)
                            if (d.v == assignment.pattern_vertex) {
                                d.values.reset(assignment.target_vertex);
                                d.count = d.values.count();
                                done = done || (0 == d.count);
                                break;
                            }
                    });

                if (done) {
                    result.complete = true;
                    break;
                }

                searcher.watches.clear_new_nogoods();

                // the schedule that bounds this round (stage 1's budget, or the user's)
                RestartsSchedule * round_schedule = active_schedule;

                ++result.propagations;
                if (searcher.propagate(true, domains, assignments)) {
                    auto assignments_copy = assignments;

                    const bool tentative = staging && params.split_components;
                    if (tentative && split_proof)
                        split_proof->start_tentative();
                    auto search_result = searcher.restarting_search(assignments_copy, domains, result.nodes, result.propagations,
                        result.solution_count, 0, *round_schedule);
                    if (tentative) {
                        if (search_result == SearchResult::Restart) {
                            // The search has backed the proof up to level 0, but what it
                            // logged at its own levels can mention the gates that are about
                            // to go, so that goes first.
                            if (proof)
                                proof->forget_level(1);
                            if (split_proof)
                                split_proof->take_back_tentative();
                            searcher.forget_statement_entries();
                            result.solution_count = loooong{0};
                        }
                        else if (split_proof)
                            split_proof->keep_tentative();
                    }

                    switch (search_result) {
                    case SearchResult::Satisfiable:
                        searcher.save_result(assignments_copy, result);
                        // when counting, reaching here means the enumerate callback asked
                        // us to stop (e.g. a solution limit), so the search is not complete
                        result.complete = ! params.count_solutions;
                        done = true;
                        break;

                    case SearchResult::SatisfiableButKeepGoing:
                    case SearchResult::Unsatisfiable:
                        result.complete = true;
                        done = true;
                        // the statement's root: what root propagation fixed, and the node
                        // the search derived that everything else lies in
                        if (split_proof && ! searcher.statement_entries().empty()) {
                            vector<pair<int, int>> fixed;
                            for (auto & a : assignments)
                                fixed.emplace_back(a.assignment.pattern_vertex, a.assignment.target_vertex);
                            auto below = searcher.statement_entries().front().second;
                            // (with nothing below, what was fixed is the whole solution,
                            // which is the empty one if the pattern has no vertices)
                            if (-1 == below)
                                statement_root = split_proof->cube(fixed);
                            else if (fixed.empty())
                                statement_root = below;
                            else
                                statement_root = split_proof->conjunction({split_proof->cube(fixed), below});
                        }
                        break;

                    case SearchResult::Aborted:
                        done = true;
                        break;

                    case SearchResult::SplitTooLarge:
                        throw std::logic_error{"a split that was too large was not caught"};

                    case SearchResult::Restart:
                        // Stage-1 -> Stage-2 transition (once): the cheap round did not
                        // conclude, so build (and, when proving, derive) the supplemental
                        // graphs now -- the proof is at level 0 here, the restart having
                        // backed up to top -- then re-filter and continue under the user's
                        // schedule. state.model is non-const (the model grows here).
                        if (staging) {
                            state.model->build_supplemental_graphs();
                            if (! model.tighten_domains_with_supplementals(domains)) {
                                result.complete = true;
                                done = true;
                            }
                            // Root propagation only propagates domains that are not fixed
                            // yet, so the vertices Stage 1 fixed at the root would never
                            // have their supplemental adjacency propagated, and Stage 2's
                            // root would be weaker than an unstaged one. So unfix them, and
                            // let the next round's root propagation fix them again, with
                            // the supplementals.
                            for (auto & d : domains)
                                d.fixed = false;
                            assignments.clear();
                            staging = false;
                            searcher.set_splitting(true);
                            active_schedule = params.restarts_schedule.get();
                        }
                        break;
                    }
                }
                else {
                    if (proof)
                        proof->root_propagation_failed();
                    result.complete = true;
                    done = true;
                }

                round_schedule->did_a_restart();
            }

            searcher.finish_counting_symmetric_solutions(result.solution_count, result.complete);

            keep_complete_only_if_in_time(params, result);

            if (params.restarts_schedule->might_restart())
                result.extra_stats.emplace_back("restarts = " + to_string(number_of_restarts));
            if (params.staged)
                result.extra_stats.emplace_back("staged_rounds = " + to_string(staging ? 1 : 2));

            result.extra_stats.emplace_back("shape_graphs = " + to_string(model.max_graphs));

            result.extra_stats.emplace_back("search_time = " + to_string(duration_cast<milliseconds>(steady_clock::now() - search_start_time).count()));

            if (might_have_watches(params)) {
                result.extra_stats.emplace_back("nogoods_size = " + to_string(searcher.watches.nogoods.size()));

                map<int, int> nogoods_lengths;
                for (auto & n : searcher.watches.nogoods)
                    nogoods_lengths[n.literals.size()]++;

                string nogoods_lengths_str;
                for (auto & n : nogoods_lengths) {
                    nogoods_lengths_str += " ";
                    nogoods_lengths_str += to_string(n.first) + ":" + to_string(n.second);
                }
                result.extra_stats.emplace_back("nogoods_lengths =" + nogoods_lengths_str);
            }

            searcher.add_extra_stats(result.extra_stats);
            model.add_extra_stats(result.extra_stats);
            return result;
        }
    };

    struct VertexToVertexMappingHash
    {
        auto operator()(const VertexToVertexMapping & v) const -> size_t
        {
            size_t result{0};
            for (auto & [p, t] : v) {
                hash_combine(result, p);
                hash_combine(result, t);
            }
            return result;
        }
    };

    struct ThreadedSolver : HomomorphismSolver
    {
        unsigned n_threads;

        // with a sample to take, where it goes
        SolutionReservoir * reservoir;

        ThreadedSolver(SolveState & s, const HomomorphismParams & p,
            const std::shared_ptr<Proof> & r, unsigned t, SolutionReservoir * e) :
            HomomorphismSolver(s, p, r),
            n_threads(t),
            reservoir(e)
        {
        }

        auto solve() -> HomomorphismResult
        {
            mutex common_result_mutex;
            HomomorphismResult common_result;
            string by_thread_nodes, by_thread_propagations;

            // domains (the canonical root domains, carried in the shared solve state;
            // each thread takes its own working copy below)
            Domains & common_domains = state.domains;
            common_domains = Domains(model.pattern_size, HomomorphismDomain{model.target_size});
            if (! model.initialise_domains(common_domains)) {
                common_result.complete = true;
                keep_complete_only_if_in_time(params, common_result);
                return common_result;
            }

            // start search timer
            auto search_start_time = steady_clock::now();

            vector<thread> threads;
            threads.reserve(n_threads);

            vector<unique_ptr<HomomorphismSearcher>> searchers{n_threads};

            // each thread keeps its own nogood store (the threaded search is the
            // terminal, unbounded step, so these are not the carried state.watches)
            vector<Watches<HomomorphismAssignment, HomomorphismAssignmentWatchTable>> thread_watches{n_threads};

            barrier wait_for_new_nogoods_barrier{n_threads}, synced_nogoods_barrier{n_threads};
            atomic<bool> restart_synchroniser{false};

            // whether any thread stopped before its search was over
            atomic<bool> stopped_early{false};

            mutex duplicate_filter_set_mutex;
            unordered_set<VertexToVertexMapping, VertexToVertexMappingHash> duplicate_filter_set;

            function<auto(unsigned)->void> work_function =
                [&searchers, &common_domains, &thread_watches, &threads, &work_function,
                    &model = this->model, &params = this->params, proof = this->proof, n_threads = this->n_threads,
                    &common_result, &common_result_mutex, &by_thread_nodes, &by_thread_propagations,
                    &wait_for_new_nogoods_barrier, &synced_nogoods_barrier, &restart_synchroniser, &stopped_early,
                    &duplicate_filter_set, &duplicate_filter_set_mutex, reservoir = this->reservoir](unsigned t) -> void {
                // do the search
                HomomorphismResult thread_result;

                bool just_the_first_thread = (0 == t) && params.delay_thread_creation;

                searchers[t] = make_unique<HomomorphismSearcher>(
                    model, params, [&](const HomomorphismAssignments & a) -> bool {
                        VertexToVertexMapping v;
                        searchers[t]->expand_to_full_result(a, v);
                        unique_lock<mutex> lock{duplicate_filter_set_mutex};
                        if (! duplicate_filter_set.insert(v).second)
                            return false;
                        if (reservoir)
                            reservoir->add([&] { return v; });
                        return true;
                    },
                    proof, thread_watches[t]);
                if (0 != t)
                    searchers[t]->set_seed(params.heuristic_seed + t);

                unsigned number_of_restarts = 0;

                Domains domains = common_domains;

                // each thread has its own trail
                HomomorphismAssignments thread_assignments{model.pattern_size};

                // each thread needs its own restarts schedule
                unique_ptr<RestartsSchedule> thread_restarts_schedule;
                if (0 == t || ! params.triggered_restarts)
                    thread_restarts_schedule.reset(params.restarts_schedule->clone());
                else
                    thread_restarts_schedule = make_unique<SyncedRestartSchedule>(restart_synchroniser);

                while (true) {
                    ++number_of_restarts;

                    if (! just_the_first_thread) {
                        wait_for_new_nogoods_barrier.arrive_and_wait();

                        for (unsigned u = 0; u < n_threads; ++u)
                            if (t != u)
                                searchers[t]->watches.gather_nogoods_from(searchers[u]->watches);

                        // start watching new nogoods
                        if (searchers[t]->watches.apply_new_nogoods(
                                [&](const HomomorphismAssignment & assignment) {
                                    for (auto & d : domains)
                                        if (d.v == assignment.pattern_vertex) {
                                            d.values.reset(assignment.target_vertex);
                                            d.count = d.values.count();
                                            break;
                                        }
                                })) {
                            // An empty nogood says that nothing is left. A thread that stops
                            // posts one to stop the others too, but a restart also does, if it
                            // comes just as the search has finished.
                            if (! stopped_early)
                                thread_result.complete = true;
                            break;
                        }

                        if (0 == t) {
                            restart_synchroniser.store(false);
                            duplicate_filter_set.clear();
                        }

                        synced_nogoods_barrier.arrive_and_wait();

                        searchers[t]->watches.clear_new_nogoods();
                    }

                    ++thread_result.propagations;
                    if (searchers[t]->propagate(true, domains, thread_assignments)) {
                        auto assignments_copy = thread_assignments;

                        switch (searchers[t]->restarting_search(assignments_copy, domains, thread_result.nodes, thread_result.propagations,
                            thread_result.solution_count, 0, *thread_restarts_schedule)) {
                        case SearchResult::Satisfiable:
                            searchers[t]->save_result(assignments_copy, thread_result);
                            // as for the sequential search: when counting, the enumerate
                            // callback asked us to stop, so the search is not complete
                            thread_result.complete = ! params.count_solutions;
                            if (! thread_result.complete)
                                stopped_early = true;
                            params.timeout->trigger_early_abort();
                            searchers[t]->watches.post_nogood(Nogood<HomomorphismAssignment>{});
                            break;

                        case SearchResult::SatisfiableButKeepGoing:
                            thread_result.complete = true;
                            params.timeout->trigger_early_abort();
                            searchers[t]->watches.post_nogood(Nogood<HomomorphismAssignment>{});
                            break;

                        case SearchResult::Unsatisfiable:
                            thread_result.complete = true;
                            params.timeout->trigger_early_abort();
                            searchers[t]->watches.post_nogood(Nogood<HomomorphismAssignment>{});
                            break;

                        case SearchResult::Aborted:
                            stopped_early = true;
                            searchers[t]->watches.post_nogood(Nogood<HomomorphismAssignment>{});
                            break;

                        case SearchResult::SplitTooLarge:
                            // splitting is refused with threads
                            throw std::logic_error{"a split in threaded search"};

                        case SearchResult::Restart:
                            break;
                        }
                    }
                    else {
                        thread_result.complete = true;
                        searchers[t]->watches.post_nogood(Nogood<HomomorphismAssignment>{});
                        params.timeout->trigger_early_abort();
                    }

                    if (0 == t)
                        restart_synchroniser.store(true);
                    thread_restarts_schedule->did_a_restart();

                    if (params.delay_thread_creation && just_the_first_thread) {
                        if (! thread_result.complete) {
                            just_the_first_thread = false;
                            for (unsigned u = 1; u < n_threads; ++u)
                                threads.emplace_back([&, u]() { work_function(u); });
                        }
                        else
                            break;
                    }
                }

                if (params.delay_thread_creation && 0 == t)
                    for (auto & th : threads)
                        th.join();

                searchers[t]->add_extra_stats(thread_result.extra_stats);

                unique_lock<mutex> lock{common_result_mutex};
                if (! thread_result.mapping.empty())
                    common_result.mapping = move(thread_result.mapping);
                common_result.nodes += thread_result.nodes;
                common_result.propagations += thread_result.propagations;
                common_result.solution_count += thread_result.solution_count;
                common_result.complete = common_result.complete || thread_result.complete;
                for (auto & x : thread_result.extra_stats)
                    common_result.extra_stats.push_back("t" + to_string(t) + "_" + x);

                by_thread_nodes.append(" " + to_string(thread_result.nodes));
                by_thread_propagations.append(" " + to_string(thread_result.propagations));
            };

            if (params.delay_thread_creation)
                work_function(0);
            else {
                for (unsigned u = 0; u < n_threads; ++u)
                    threads.emplace_back([&, u]() { work_function(u); });

                for (auto & th : threads)
                    th.join();
            }

            keep_complete_only_if_in_time(params, common_result);

            common_result.extra_stats.emplace_back("by_thread_nodes =" + by_thread_nodes);
            common_result.extra_stats.emplace_back("by_thread_propagations =" + by_thread_propagations);
            common_result.extra_stats.emplace_back("search_time = " + to_string(duration_cast<milliseconds>(steady_clock::now() - search_start_time).count()));

            return common_result;
        }
    };

    // --- Solve pipeline -------------------------------------------------------------
    //
    // The top-level solve is expressed as a sequence of steps over a shared context.
    // Each step may transform the context and may conclude the problem (emitting the
    // proof's conclusion); the driver runs them in registration order until one
    // concludes, with the search as the terminal step. This is the skeleton of the
    // unified pipeline described in dev_docs/preprocessor-refactor.md; later phases fold
    // the model, domains and watches into a single SolveState and turn the preprocessing
    // filters and supplemental-graph builders into steps too.

    enum class StepOutcome
    {
        Continue, // carry on to the next step
        Concluded // the problem is decided; stop the pipeline
    };

    struct SolveContext
    {
        const InputGraph & pattern;
        const InputGraph & target;
        const HomomorphismParams & params;
        const shared_ptr<Proof> & proof;
        HomomorphismProofs * hom_proofs = nullptr;
        SplitProof * split_proof = nullptr;
        SolveState state;
        HomomorphismResult result;
    };

    struct SolveStep
    {
        virtual ~SolveStep() = default;
        virtual auto run(SolveContext & ctx) -> StepOutcome = 0;
    };

    // Emit the OPB model through the solver-proofs layer (variables, (local-)injectivity,
    // adjacency / induced non-edges, the preserved set, then finalise + loop-fix). Runs
    // first so the later steps' proof conclusions can reference the model. No-op when
    // proof logging is off.
    struct EmitProofModelStep : SolveStep
    {
        auto run(SolveContext & ctx) -> StepOutcome override
        {
            if (ctx.hom_proofs)
                ctx.hom_proofs->emit_model(ctx.pattern, ctx.target, ctx.params);
            return StepOutcome::Continue;
        }
    };

    // If we are finding a non-shrinking mapping and the pattern has more vertices than
    // the target, there is trivially no solution.
    struct PatternBiggerThanTargetStep : SolveStep
    {
        auto run(SolveContext & ctx) -> StepOutcome override
        {
            if (! (is_nonshrinking(ctx.params) && (ctx.pattern.size() > ctx.target.size())))
                return StepOutcome::Continue;

            if (ctx.proof) {
                ctx.hom_proofs->failure_due_to_pattern_bigger_than_target();
                if (ctx.params.count_solutions)
                    ctx.proof->finish_enumeration_proof(0, true);
                else
                    ctx.proof->finish_unsat_proof();
            }

            // A complete refutation: no search was needed, but none was cut short either.
            ctx.result = HomomorphismResult{};
            ctx.result.complete = true;
            ctx.result.extra_stats.emplace_back("pattern_bigger_than_target = true");
            return StepOutcome::Concluded;
        }
    };

    // If the target has a loop and we only need a single non-injective mapping, map
    // every pattern vertex onto the loop.
    struct TargetLoopShortcutStep : SolveStep
    {
        auto run(SolveContext & ctx) -> StepOutcome override
        {
            const auto & params = ctx.params;
            const auto & pattern = ctx.pattern;
            const auto & target = ctx.target;

            // Not for induced: mapping every pattern vertex onto one self-looped target vertex
            // sends each pattern non-edge to that loop -- an edge -- which an induced mapping
            // forbids. Not with assumptions either, which may send a vertex somewhere else.
            if (! ((params.injectivity == Injectivity::NonInjective) && ! params.induced && ! pattern.has_vertex_labels() && ! pattern.has_edge_labels() && target.loopy() && ! params.count_solutions && ! params.enumerate_callback && params.assumptions.empty()))
                return StepOutcome::Continue;

            HomomorphismResult result;
            result.extra_stats.emplace_back("used_loops_property = true");
            result.complete = true;
            int loop = -1;
            for (int t = 0; t < target.size(); ++t)
                if (target.adjacent(t, t)) {
                    loop = t;
                    break;
                }

            for (int n = 0; n < pattern.size(); ++n)
                result.mapping.emplace(n, loop);

            ++result.solution_count;

            // No search happened, but a decision proof still has to log the solution it
            // claims; without this the proof concluded nothing at all.
            if (ctx.proof) {
                vector<pair<NamedVertex, NamedVertex>> solution;
                for (int n = 0; n < pattern.size(); ++n)
                    solution.emplace_back(ctx.hom_proofs->pattern_vertex(n), ctx.hom_proofs->target_vertex(loop));
                ctx.proof->post_solution(solution);
                ctx.proof->finish_sat_proof();
            }

            ctx.result = move(result);
            return StepOutcome::Concluded;
        }
    };

    // If the pattern is a clique, solve it with the clique algorithm instead.
    struct CliqueShortcutStep : SolveStep
    {
        auto run(SolveContext & ctx) -> StepOutcome override
        {
            const auto & params = ctx.params;
            const auto & pattern = ctx.pattern;
            const auto & target = ctx.target;

            // Not for an induced mapping into a target with loops: a simple-clique pattern is
            // loopless, so an induced mapping must avoid self-looped target vertices, but the
            // clique algorithm ignores loops and may map a pattern vertex onto one.
            //
            // Not for a directed target either: it is the target that gets handed to the
            // clique solver, which has no notion of edge direction and would hold a "clique"
            // together with one-way arcs (issue #93). is_simple_clique() rules out a directed
            // pattern for the same reason.
            //
            // can_use_clique() carries the injectivity premise the reduction needs (#94),
            // rather than leaving it to the fact that TargetLoopShortcutStep usually gets
            // there first.
            if (! (can_use_clique(params, target.loopy()) && is_simple_clique(pattern) && ! target.directed() && ! (params.induced && target.loopy())))
                return StepOutcome::Continue;

            CliqueParams clique_params;
            clique_params.timeout = params.timeout;
            clique_params.start_time = params.start_time;
            clique_params.decide = make_optional(pattern.size());
            clique_params.restarts_schedule = make_unique<NoRestartsSchedule>();

            // The empty pattern has the empty mapping, which is all a proof needs to say. (The
            // clique solver is no help here: deciding 0 underflows its unsigned incumbent.)
            if (ctx.proof && 0 == pattern.size()) {
                ctx.proof->post_solution(vector<pair<NamedVertex, NamedVertex>>{});
                ctx.proof->finish_sat_proof();
                HomomorphismResult result;
                result.complete = true;
                ctx.result = move(result);
                return StepOutcome::Concluded;
            }

            // Only the (k-1)-core of the target can hold a K_k, so peel off every vertex with
            // fewer than k-1 neighbours left, repeatedly, and give the clique solver what remains.
            // This is cheap, and it is what keeps a proof small on a large sparse target, where
            // the root colour bound would otherwise range over every vertex. It is done with or
            // without a proof, so that the search is the same either way.
            int k = pattern.size();
            vector<vector<int>> neighbours(target.size());
            target.for_each_edge([&](int f, int t, string_view) {
                if (f != t)
                    neighbours[f].push_back(t);
            });
            vector<int> degree(target.size()), removal_order;
            vector<bool> removed(target.size(), false);
            for (int t = 0; t < target.size(); ++t) {
                degree[t] = neighbours[t].size();
                if (degree[t] < k - 1) {
                    removed[t] = true;
                    removal_order.push_back(t);
                }
            }
            for (unsigned i = 0; i < removal_order.size(); ++i)
                for (auto & u : neighbours[removal_order[i]])
                    if (! removed[u] && --degree[u] < k - 1) {
                        removed[u] = true;
                        removal_order.push_back(u);
                    }

            vector<int> core, core_index(target.size(), -1);
            for (int t = 0; t < target.size(); ++t)
                if (! removed[t]) {
                    core_index[t] = core.size();
                    core.push_back(t);
                }

            // The clique solver's proof runs over "target vertex t is used" variables, which
            // the proofs layer ties to the assignment variables, so it checks against the
            // unchanged homomorphism model. We log the solution and conclusion ourselves.
            if (ctx.proof) {
                ctx.hom_proofs->prepare_clique_shortcut(pattern, target, removal_order, core);
                clique_params.extend_proof = ctx.proof;
                clique_params.proof_concluded_by_caller = true;
            }

            HomomorphismResult result;
            if (int(core.size()) >= k) {
                InputGraph core_graph(core.size(), false, false);
                for (unsigned i = 0; i < core.size(); ++i)
                    for (auto & u : neighbours[core[i]])
                        if (core_index[u] > int(i))
                            core_graph.add_edge(i, core_index[u]);

                auto clique_result = solve_clique_problem(core_graph, clique_params);

                // now translate the result back into what we expect
                int v = 0;
                for (auto & m : clique_result.clique) {
                    result.mapping.emplace(v++, core[m]);
                    // the clique solver can find a bigger clique than we ask for
                    if (v >= pattern.size())
                        break;
                }
                result.nodes = clique_result.nodes;
                result.extra_stats = move(clique_result.extra_stats);
                result.complete = clique_result.complete;
            }
            else
                // too few vertices survive to hold the pattern, and the proof's objective says so
                result.complete = true;

            result.extra_stats.emplace_back("used_clique_solver = true");
            result.extra_stats.emplace_back("clique_core_size = " + to_string(core.size()));

            if (ctx.proof) {
                if (! result.mapping.empty()) {
                    vector<pair<NamedVertex, NamedVertex>> solution;
                    for (auto & [p, t] : result.mapping)
                        solution.emplace_back(ctx.hom_proofs->pattern_vertex(p), ctx.hom_proofs->target_vertex(t));
                    ctx.proof->post_solution(solution);
                    ctx.proof->finish_sat_proof();
                }
                else if (result.complete)
                    ctx.proof->finish_unsat_proof();
                else
                    ctx.proof->finish_unknown_proof();
            }

            ctx.result = move(result);
            return StepOutcome::Concluded;
        }
    };

    // Build the constraint model and run the search. The terminal step: it always
    // concludes (with a solution, unsat, or an aborted/partial result).
    struct MainSolveStep : SolveStep
    {
        auto run(SolveContext & ctx) -> StepOutcome override
        {
            const auto & pattern = ctx.pattern;
            const auto & target = ctx.target;
            const auto & params = ctx.params;
            const auto & proof = ctx.proof;

            // Build the model now -- after the cheap shortcut steps have had their
            // chance to conclude -- into the carried state, where the search steps
            // (and, later, staged builder / filter steps) read it.
            ctx.state.model = make_unique<HomomorphismModel>(target, pattern, params, proof, ctx.hom_proofs);
            auto & model = *ctx.state.model;

            // The loop-cancelled adjacency derivations were deferred out of the model
            // emission (Phase 5 cost ordering): the cheap concluding steps above run first
            // and, on an easy refutation, pay nothing for them. We have reached search, so
            // emit them now -- before prepare()'s degree pols cite the @adj labels.
            if (ctx.hom_proofs) {
                ctx.hom_proofs->prove_pattern_order(model.pattern_orbits_to_order);
                ctx.hom_proofs->derive_loop_fixed_adjacencies();
            }

            if (! model.prepare()) {
                HomomorphismResult result;
                result.extra_stats.emplace_back("model_consistent = false");
                // The model's own stats belong here as much as on any other path: this is
                // where the whole-instance degree-sequence refutation concludes, and
                // dropping them made that filter invisible to anything reading the result.
                model.add_extra_stats(result.extra_stats);
                result.complete = true;
                keep_complete_only_if_in_time(params, result);
                if (proof) {
                    if (params.count_solutions)
                        proof->finish_enumeration_proof(0, result.complete);
                    else if (result.complete)
                        proof->finish_unsat_proof();
                    else
                        proof->finish_unknown_proof();
                }
                ctx.result = move(result);
                return StepOutcome::Concluded;
            }

            // With a counting statement, the search writes it and proves the count by it,
            // instead of logging each solution.
            auto * const split_proof = ctx.split_proof;
            vector<int> orbit_sizes;
            for (auto & orbit : model.pattern_orbits_to_order)
                orbit_sizes.push_back(orbit.others.size() + 1);
            if (split_proof)
                split_proof->begin(orbit_sizes);

            // Without splitting, every solution is visited, so a sample is picked as they go by.
            optional<SolutionReservoir> reservoir;
            if (params.sample_solutions && ! split_proof)
                reservoir.emplace(*params.sample_solutions, params.sample_seed);
            auto * const reservoir_if_any = reservoir ? &*reservoir : nullptr;

            HomomorphismResult result;
            optional<int> statement_root;
            if (1 == params.n_threads) {
                SequentialSolver solver(ctx.state, params, proof);
                solver.split_proof = split_proof;
                solver.reservoir = reservoir_if_any;
                result = solver.solve();
                statement_root = solver.statement_root;
            }
            else {
                if (! params.restarts_schedule->might_restart())
                    throw UnsupportedConfiguration{"Threaded search requires restarts"};

                unsigned n_threads = how_many_threads(params.n_threads);
                ThreadedSolver solver(ctx.state, params, proof, n_threads, reservoir_if_any);
                result = solver.solve();
            }

            // each solution found stands for this many
            for (auto & size : orbit_sizes)
                result.solution_count *= loooong{size};

            if (split_proof) {
                if (statement_root) {
                    split_proof->finish(*statement_root);
                    if (params.split_statement)
                        result.extra_stats.emplace_back("split_statement_file = " + *params.split_statement);
                    split_proof->add_stats(result.extra_stats);
                    if (params.sample_solutions && result.complete)
                        for (auto & values : sample_counting_statement(split_proof->statement(), *params.sample_solutions, params.sample_seed)) {
                            auto & mapping = result.sampled_solutions.emplace_back();
                            for (unsigned p = 0; p < values.size(); ++p)
                                mapping.emplace(p, values[p]);
                        }
                }
                else if (proof) {
                    if (result.complete)
                        proof->finish_enumeration_proof(0, true);
                    else
                        proof->finish_unknown_proof();
                }
            }
            else if (proof) {
                // (that these are also the solutions a sample came from is not something a
                // proof can say)
                if (params.count_solutions)
                    // counting / enumeration: a complete search yields ENUMERATION_COMPLETE,
                    // otherwise (timeout or solution limit) ENUMERATION_PARTIAL
                    proof->finish_enumeration_proof(result.solution_count, result.complete);
                else if (result.complete && result.mapping.empty())
                    proof->finish_unsat_proof();
                else if (! result.mapping.empty())
                    proof->finish_sat_proof();
                else
                    proof->finish_unknown_proof();
            }

            if (reservoir && result.complete)
                result.sampled_solutions = reservoir->take();

            ctx.result = move(result);
            return StepOutcome::Concluded;
        }
    };
}

auto gss::solve_homomorphism_problem(
    const InputGraph & pattern,
    const InputGraph & target,
    const HomomorphismParams & params) -> HomomorphismResult
{
    // Staged solving uses an internal bounded search round (a restart) as its budget, so it
    // only makes sense for the sequential engine; threaded staging is a later refinement.
    if (params.staged && 1 != params.n_threads)
        throw UnsupportedConfiguration{"Staged solving requires sequential search, use --threads 1"};
    // (Staged counting works, with or without proof: the Stage-1 -> Stage-2 transition is a
    // restart, and the restart-resumption nogoods keep Stage 2 from re-counting what Stage 1
    // already counted -- as long as the watch machinery is enabled under staging, see
    // might_have_watches. Under proof, the solutions Stage 1 logged stay blocked across the
    // restart; see "Conclusions" in dev_docs/proof-logging.md.)

    // A vertex that does not exist is the caller's mistake whatever the instance turns out to
    // be, so say so even where a step below would conclude before anything looked it up.
    for (auto & p : params.branch_first_on)
        vertex_from_user(pattern, p, "pattern");
    for (auto & t : params.branch_assigning_first)
        vertex_from_user(target, t, "target");
    for (auto & [p, t] : params.assumptions) {
        vertex_from_user(pattern, p, "pattern");
        vertex_from_user(target, t, "target");
    }

    if (params.sample_solutions && ! params.count_solutions)
        throw UnsupportedConfiguration{"Sampling solutions needs --count-solutions"};

    // Splitting into components counts each component's solutions without visiting the
    // combinations, so it needs everything that relates two components to be a constraint it
    // knows how to combine: that two images differ, and nothing else. Local injectivity
    // would fit that too, but it is refused because its proofs are not written.
    if (params.split_statement && ! params.split_components)
        throw UnsupportedConfiguration{"A counting statement needs splitting into components"};
    if (params.split_table_limit && ! params.split_components)
        throw UnsupportedConfiguration{"A limit on the tables of splits needs splitting into components"};
    if (params.split_components) {
        if (0 == *params.split_components)
            throw UnsupportedConfiguration{"Splitting into components needs a limit of at least 1, since every split has at least one possible footprint"};
        if (! params.count_solutions)
            throw UnsupportedConfiguration{"Splitting into components needs --count-solutions"};
        if (params.enumerate_callback)
            throw UnsupportedConfiguration{"Splitting into components counts solutions without visiting them, so it cannot print them or stop at a limit"};
        if (params.proof_options && ! params.split_statement)
            throw UnsupportedConfiguration{"Proof logging with splitting into components needs a counting statement"};
        if (params.injectivity == Injectivity::LocallyInjective)
            throw UnsupportedConfiguration{"Splitting into components cannot be used with local injectivity"};
        if (params.induced)
            throw UnsupportedConfiguration{"Splitting into components cannot be used with induced mappings"};
        if (1 != params.n_threads || params.restarts_schedule->might_restart())
            throw UnsupportedConfiguration{"Splitting into components needs a sequential search without restarts, use --restarts none"};
        if (! params.pattern_less_constraints.empty() || ! params.target_occur_less_constraints.empty())
            throw UnsupportedConfiguration{"Splitting into components cannot be used with less-constraints"};
    }

    // Putting the images of the pattern's vertices in order is a constraint like any other, except
    // that every solution then stands for the same number of others. That is only so if
    // the vertices of an orbit have different images.
    if (Symmetries::Order == params.target_symmetries)
        throw UnsupportedConfiguration{"Only the pattern's symmetries can be used by ordering"};
    if (Symmetries::Order == params.pattern_symmetries) {
        if (! params.count_solutions)
            throw UnsupportedConfiguration{"Ordering by the pattern's symmetries is only for counting"};
        if (Injectivity::Injective != params.injectivity)
            throw UnsupportedConfiguration{"Ordering by the pattern's symmetries needs injectivity"};
        if (Symmetries::Ignore != params.target_symmetries)
            throw UnsupportedConfiguration{"Ordering by the pattern's symmetries cannot be used with the target's symmetries"};
        if (params.proof_options && ! params.split_statement)
            throw UnsupportedConfiguration{"Proof logging when ordering by the pattern's symmetries needs a counting statement"};
    }

    // What symmetry deletes is implied, so it goes with anything else that is, and that only
    // leaves out what is not implied or not symmetric.
    if (Symmetries::Ignore != params.pattern_symmetries || Symmetries::Ignore != params.target_symmetries) {
        // When counting, it is not implied: each solution found counts for those deleted because of
        // it. So every one has to be found exactly once, in one search, and there is only the count.
        if (params.count_solutions && (params.enumerate_callback || params.sample_solutions))
            throw UnsupportedConfiguration{"Counting with symmetries does not visit every solution, so it cannot print or sample them, or stop at a limit"};
        if (params.count_solutions && Symmetries::Order != params.pattern_symmetries) {
            if (Symmetries::Skip == params.pattern_symmetries || Symmetries::Skip == params.target_symmetries)
                throw UnsupportedConfiguration{"Counting with symmetries has to delete, because propagation could find a solution that is only skipped"};
            if (params.proof_options)
                throw UnsupportedConfiguration{"Proof logging cannot be used when counting with symmetries by deleting"};
            if (1 != params.n_threads || params.staged || params.restarts_schedule->might_restart())
                throw UnsupportedConfiguration{"Counting with symmetries needs a sequential search without restarts or staging, use --restarts none"};
            if (params.split_components)
                throw UnsupportedConfiguration{"Counting with symmetries by deleting cannot be used with splitting into components"};
        }
        if (Symmetries::Ignore != params.pattern_symmetries && Symmetries::Ignore != params.target_symmetries &&
            params.pattern_symmetries != params.target_symmetries)
            throw UnsupportedConfiguration{"Pattern and target symmetries cannot be used in different ways"};
        if (! params.assumptions.empty())
            throw UnsupportedConfiguration{"Symmetries cannot be used with assumptions, which are not symmetric"};
        if (! params.pattern_less_constraints.empty() || ! params.target_occur_less_constraints.empty())
            throw UnsupportedConfiguration{"Symmetries cannot be used with less-constraints"};
    }

    // start by setting up proof logging, if necessary
    shared_ptr<Proof> proof;
    if (params.proof_options) {
        // proof logging is currently incompatible with a whole load of "extra" features,
        // but can be adapted to support most of them
        if (1 != params.n_threads)
            throw UnsupportedConfiguration{"Proof logging cannot yet be used with threads"};
        if (! params.pattern_less_constraints.empty() || ! params.target_occur_less_constraints.empty())
            throw UnsupportedConfiguration{"Proof logging cannot yet be used with less-constraints"};
        if (pattern.has_vertex_labels() || pattern.has_edge_labels())
            throw UnsupportedConfiguration{"Proof logging cannot yet be used on labelled graphs"};
        proof = make_shared<Proof>(*params.proof_options);
    }

    // The solver-proofs middle layer (owns vertex naming + the homomorphism-specific
    // derivations). Created here so it spans the whole solve: the OPB model emission
    // step below and the model's later supplemental / filter proofs share this one
    // instance. Null when proof logging is off.
    unique_ptr<HomomorphismProofs> hom_proofs;
    if (proof)
        hom_proofs = make_unique<HomomorphismProofs>(proof, pattern, target);

    // The solve runs as a pipeline of steps over a shared context, in registration
    // order, stopping at the first step that concludes the problem; the search is the
    // terminal step (see dev_docs/preprocessor-refactor.md).
    // The counting statement's file is opened before any step can conclude, so that however
    // this ends, unless the statement is finished, no file is left: neither part of this
    // one, nor one from an earlier run that could be mistaken for it. A sample needs the
    // statement too, with or without a file.
    unique_ptr<SplitProof> split_proof;
    if (params.split_statement || (params.split_components && params.sample_solutions))
        split_proof = make_unique<SplitProof>(proof, hom_proofs.get(), pattern.size(), target.size(), params.split_statement,
            params.sample_solutions.has_value(), params.split_cache_limit);

    SolveContext ctx{pattern, target, params, proof, hom_proofs.get(), split_proof.get(), {}, {}};

    vector<unique_ptr<SolveStep>> steps;
    steps.push_back(make_unique<EmitProofModelStep>()); // emit the OPB model
    steps.push_back(make_unique<PatternBiggerThanTargetStep>()); // trivial size refutation
    steps.push_back(make_unique<TargetLoopShortcutStep>()); // non-injective target-loop shortcut
    steps.push_back(make_unique<CliqueShortcutStep>()); // clique-pattern reduction
    steps.push_back(make_unique<MainSolveStep>()); // build model + search (terminal)

    for (auto & step : steps)
        if (step->run(ctx) == StepOutcome::Concluded)
            break;

    return move(ctx.result);
}
