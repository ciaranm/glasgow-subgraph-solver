set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

link_libraries(glasgow_subgraphs)

add_executable(glasgow_subgraph_solver glasgow_subgraph_solver.cc)
target_link_libraries(glasgow_subgraph_solver PRIVATE cxxopts)

add_executable(glasgow_clique_solver glasgow_clique_solver.cc)
target_link_libraries(glasgow_clique_solver PRIVATE cxxopts)

add_executable(glasgow_common_subgraph_solver glasgow_common_subgraph_solver.cc)
target_link_libraries(glasgow_common_subgraph_solver PRIVATE cxxopts)

add_executable(create_random_graph create_random_graph.cc)
target_link_libraries(create_random_graph PRIVATE cxxopts)

add_executable(convert_to_lad convert_to_lad.cc)
target_link_libraries(convert_to_lad PRIVATE cxxopts)

add_executable(convert_to_json convert_to_json.cc)
target_link_libraries(convert_to_json PRIVATE cxxopts)

add_executable(count_statement count_statement.cc)
target_link_libraries(count_statement PRIVATE cxxopts)

# The worked example in dev_docs/split-counting.md: its count, and its statement as rendered
# there. Needs no external tools.
add_test(NAME split_worked_example
    COMMAND ${CMAKE_SOURCE_DIR}/test-instances/split_worked_example.bash
        $<TARGET_FILE:glasgow_subgraph_solver> $<TARGET_FILE:count_statement>
        ${CMAKE_CURRENT_BINARY_DIR}/split_worked_example)

# Staged splitting on an instance that is miscounted if the first round's nogoods are let
# into the second round (dev_docs/split-counting.md, Staging). Needs no external tools.
add_test(NAME split_staged_nogood
    COMMAND ${CMAKE_SOURCE_DIR}/test-instances/split_staged_nogood.bash
        $<TARGET_FILE:glasgow_subgraph_solver>)

# Splitting at its edges: no pattern vertices, no solutions, and what is refused. Needs no
# external tools.
add_test(NAME split_boundaries
    COMMAND ${CMAKE_SOURCE_DIR}/test-instances/split_boundaries.bash
        $<TARGET_FILE:glasgow_subgraph_solver> $<TARGET_FILE:count_statement>
        ${CMAKE_CURRENT_BINARY_DIR}/split_boundaries)

# --sample-solutions, from the solver and from count_statement, and the seeds. Needs no
# external tools.
add_test(NAME sample_solutions
    COMMAND ${CMAKE_SOURCE_DIR}/test-instances/sample_solutions.bash
        $<TARGET_FILE:glasgow_subgraph_solver> $<TARGET_FILE:count_statement>
        ${CMAKE_CURRENT_BINARY_DIR}/sample_solutions)

# The JSON format over the real corpus: convert each instance, check the solver gets
# the same answer through JSON as through the original format, and check the writer's
# output is a fixed point. Needs no external tools, so it runs in every lane.
add_test(NAME json_round_trip
    COMMAND ${CMAKE_SOURCE_DIR}/test-instances/json_round_trip.bash
        $<TARGET_FILE:glasgow_subgraph_solver>
        $<TARGET_FILE:convert_to_json>
        ${CMAKE_SOURCE_DIR}/test-instances
        ${CMAKE_CURRENT_BINARY_DIR}/json_round_trip)

# Proof-size metrics over a fixed, representative matrix (see
# dev_docs/preprocessor-refactor.md). Pure measurement: it emits a TSV of the
# supplemental-graph count and OPB/PBP line counts per configuration, the baseline that
# the solve-pipeline refactor's later phases diff against. It needs no VeriPB, so it is
# registered unconditionally and runs in every lane, doubling as a proof-emission smoke
# test (under the sanitizers it exercises proof.cc across many feature combinations).
add_test(NAME proof_metrics
    COMMAND ${CMAKE_SOURCE_DIR}/test-instances/proof_metrics.bash
        $<TARGET_FILE:glasgow_subgraph_solver>
        ${CMAKE_SOURCE_DIR}/test-instances
        ${CMAKE_CURRENT_BINARY_DIR}
        ${CMAKE_CURRENT_BINARY_DIR}/proof_metrics.tsv)

# Proof-verification tests: run the solver with proof logging on a small instance
# and check the resulting proof with VeriPB. Only registered when VeriPB was found
# at configure time (find_program in the top-level CMakeLists), so a checkout
# without VeriPB still builds and runs the rest of the suite.
if(VERIPB_EXECUTABLE)
    set(GSS_PROOF_RUNNER ${CMAKE_SOURCE_DIR}/test-instances/verify_proof.bash)
    set(GSS_INSTANCES ${CMAKE_SOURCE_DIR}/test-instances)

    # Register a proof test: run <target> --prove on an instance, then check with
    # VeriPB. The second argument is the solver target; everything after it is passed
    # to the solver verbatim, so each test spells out the feature combination it
    # exercises (which is what the coverage build measures).
    function(gss_add_proof_test name target)
        add_test(NAME ${name}
            COMMAND ${GSS_PROOF_RUNNER}
                $<TARGET_FILE:${target}> ${VERIPB_EXECUTABLE}
                ${CMAKE_CURRENT_BINARY_DIR} ${name} -- ${ARGN})
    endfunction()

    # Most subgraph tests turn off clique detection, which would otherwise hand any clique
    # pattern to the clique solver and so skip what the test is about. SUB_MIN is the
    # minimal combination (also no supplemental graphs / NDS), used where a test isn't
    # specifically exercising those features.
    set(SUB glasgow_subgraph_solver --no-clique-detection)
    set(SUB_MIN ${SUB} --no-supplementals --no-nds)

    # --- Refutation (UNSAT) proofs ---
    gss_add_proof_test(proof_unsat_loopy_induced ${SUB_MIN}
        --induced --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    gss_add_proof_test(proof_unsat_loopless_induced ${SUB_MIN}
        --induced ${GSS_INSTANCES}/c3.csv ${GSS_INSTANCES}/trident.csv)

    # --- Directed instances ---
    # Each of these failed to verify, or crashed, on a directed graph: the OPB had rows only
    # for out-edges, and the supplemental-graph derivations assumed symmetric adjacency.
    # an exact-path graph's diagonal from a two-cycle (#129)
    gss_add_proof_test(proof_directed_two_cycle ${SUB} --format csv
        ${GSS_INSTANCES}/directed/two_cycle_pattern.csv ${GSS_INSTANCES}/directed/two_cycle_target.csv)
    # an exact path through an in-edge (#129)
    gss_add_proof_test(proof_directed_in_edge_path ${SUB} --format csv
        ${GSS_INSTANCES}/directed/in_edge_path_pattern.csv ${GSS_INSTANCES}/directed/in_edge_path_target.csv)
    # propagation through an in-edge, which needs the in-edge rows (#129)
    gss_add_proof_test(proof_directed_in_edge_rows ${SUB} --format csv --no-supplementals --noninjective --count-solutions
        ${GSS_INSTANCES}/directed/in_edge_rows_pattern.csv ${GSS_INSTANCES}/directed/in_edge_rows_target.csv)
    # locally injective exact paths, which crashed (#130)
    gss_add_proof_test(proof_directed_li_d ${SUB} --format csv --locally-injective
        ${GSS_INSTANCES}/directed/li_d_pattern.csv ${GSS_INSTANCES}/directed/li_d_target.csv)
    gss_add_proof_test(proof_directed_li_e ${SUB} --format csv --locally-injective --induced
        ${GSS_INSTANCES}/directed/li_e_pattern.csv ${GSS_INSTANCES}/directed/li_e_target.csv)
    gss_add_proof_test(proof_directed_li_f ${SUB} --format csv --locally-injective --count-solutions
        ${GSS_INSTANCES}/directed/li_f_pattern.csv ${GSS_INSTANCES}/directed/li_f_target.csv)
    gss_add_proof_test(proof_directed_li_g ${SUB} --format csv --locally-injective --induced --count-solutions
        ${GSS_INSTANCES}/directed/li_g_pattern.csv ${GSS_INSTANCES}/directed/li_g_target.csv)
    # a forward check that needs a supplemental row read backwards
    gss_add_proof_test(proof_directed_transposed_rows ${SUB} --format csv --count-solutions
        ${GSS_INSTANCES}/directed/transposed_rows_pattern.csv ${GSS_INSTANCES}/directed/transposed_rows_target.csv)
    # distance-3 paths, which follow arcs forwards (#74)
    gss_add_proof_test(proof_directed_distance3_paths ${SUB} --format csv --distance3 --count-solutions
        ${GSS_INSTANCES}/directed/distance3_paths_pattern.csv ${GSS_INSTANCES}/directed/distance3_paths_target.csv)
    # a distance-3 diagonal from a three-cycle
    gss_add_proof_test(proof_directed_distance3_three_cycle ${SUB} --format csv --distance3
        ${GSS_INSTANCES}/directed/distance3_three_cycle_pattern.csv ${GSS_INSTANCES}/directed/distance3_three_cycle_target.csv)
    # the clique colour bound, where an arc either way is an edge
    gss_add_proof_test(proof_directed_clique_non_edges ${SUB} --format csv --cliques --count-solutions
        ${GSS_INSTANCES}/directed/clique_non_edges_pattern.csv ${GSS_INSTANCES}/directed/clique_non_edges_target.csv)
    # the colour bound on a supplemental graph, whose rows are emitted lazily
    gss_add_proof_test(proof_directed_clique_supplementals ${SUB} --format csv --cliques --cliques-on-supplementals --count-solutions
        ${GSS_INSTANCES}/directed/clique_supplementals_pattern.csv ${GSS_INSTANCES}/directed/clique_supplementals_target.csv)
    # Undirected, the same lazy emission: the colour bound on a supplemental graph cited
    # rows that had not been emitted yet.
    gss_add_proof_test(proof_clique_supplementals_lazy ${SUB} --format csv --cliques --cliques-on-supplementals
        ${GSS_INSTANCES}/clique_supplementals_lazy_pattern.csv ${GSS_INSTANCES}/clique_supplementals_lazy_target.csv)

    # --- Solution and enumeration proofs ---
    # A preserved set is declared in the OPB and every solution is logged with the
    # solx rule at the top proof level (so it survives backtracking deletions).
    gss_add_proof_test(proof_sat_loopless_decision ${SUB_MIN}
        ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_count_loopless ${SUB_MIN}
        --count-solutions ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_partial_loopless ${SUB_MIN}
        --print-all-solutions --solution-limit 5 ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_partial_count ${SUB_MIN}
        --count-solutions --solution-limit 5 ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)

    # loop->loop mappings verify under plain VeriPB now the self-loop term is kept in
    # the adjacency constraint (issue #49).
    gss_add_proof_test(proof_sat_loopy_decision ${SUB_MIN}
        --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    gss_add_proof_test(proof_count_loopy ${SUB_MIN}
        --count-solutions --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)

    # Loops together with supplemental graphs (issue #56): the loop-bearing adjacency
    # constraints are reduced to their loop-cancelled form before being summed into the
    # supplemental-graph / degree / distance-3 pols (Proof::loop_fix_adjacencies), and
    # the induced self-loop constraint completes the model. These exercise that path.
    gss_add_proof_test(proof_supplementals_loopy ${SUB} --no-nds
        --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    gss_add_proof_test(proof_supplementals_loopy_induced ${SUB} --no-nds
        --induced --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    gss_add_proof_test(proof_count_loopy_supplementals ${SUB} --no-nds
        --count-solutions --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    gss_add_proof_test(proof_distance3_loopy ${SUB} --no-nds --distance3
        --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)

    # Dropped supplemental graphs (HomomorphismModel::_drop_useless_supplementals). In c4
    # into grid3x3, exact-path graph 2 dominates graph 1, which is dropped, but graph 2's
    # derivation still reads graph 1's target rows; graphs 3 and 4 are never allocated. In
    # path4 into k5, exact-path graph 1's target side is complete. See
    # gss/drop_supplementals_test.cc for which graphs each drops.
    gss_add_proof_test(proof_drop_dominated ${SUB}
        --format lad ${GSS_INSTANCES}/c4.lad ${GSS_INSTANCES}/grid3x3.lad)
    gss_add_proof_test(proof_drop_dominated_count ${SUB}
        --count-solutions --format lad ${GSS_INSTANCES}/c4.lad ${GSS_INSTANCES}/grid3x3.lad)
    gss_add_proof_test(proof_drop_dominated_induced_count ${SUB}
        --induced --count-solutions --format lad ${GSS_INSTANCES}/c4.lad ${GSS_INSTANCES}/grid3x3.lad)
    gss_add_proof_test(proof_drop_dominated_unsat ${SUB}
        --format lad ${GSS_INSTANCES}/c4.lad ${GSS_INSTANCES}/path5.lad)
    gss_add_proof_test(proof_drop_complete_count ${SUB}
        --count-solutions --format lad ${GSS_INSTANCES}/path4.lad ${GSS_INSTANCES}/k5.lad)

    # Induced, with pattern and target the same size: the mapping is a bijection, so the
    # original graph's degrees must match exactly, proved by a pigeonhole over the induced
    # non-adjacency rows (#122). The target has two loops, the pattern none.
    gss_add_proof_test(proof_unsat_induced_equal_size ${SUB}
        --induced --format lad ${GSS_INSTANCES}/equal_size_pattern.lad ${GSS_INSTANCES}/equal_size_target.lad)
    gss_add_proof_test(proof_count_induced_equal_size ${SUB}
        --induced --count-solutions --format lad ${GSS_INSTANCES}/equal_size_pattern.lad ${GSS_INSTANCES}/equal_size_target.lad)
    # The same, in the supplemental graphs and NDS, proved on the inverse mapping. Each pattern
    # is a permuted copy of its target with degree-preserving edge swaps, so the original
    # degrees agree, and each proof failed before: the first (with loops) is refuted through
    # exact-path degrees, the second only with distance-3 degrees, the third only with NDS.
    gss_add_proof_test(proof_count_induced_equal_size_reverse ${SUB}
        --induced --count-solutions --format lad
        ${GSS_INSTANCES}/equal_size_reverse_pattern.lad ${GSS_INSTANCES}/equal_size_reverse_target.lad)
    gss_add_proof_test(proof_count_induced_equal_size_reverse_distance3 ${SUB}
        --induced --distance3 --count-solutions --format lad
        ${GSS_INSTANCES}/equal_size_reverse_distance3_pattern.lad ${GSS_INSTANCES}/equal_size_reverse_distance3_target.lad)
    gss_add_proof_test(proof_count_induced_equal_size_reverse_nds ${SUB}
        --induced --count-solutions --format lad
        ${GSS_INSTANCES}/equal_size_reverse_nds_pattern.lad ${GSS_INSTANCES}/equal_size_reverse_nds_target.lad)

    # Counting across restarts, and staged counting, whose stage transition is a restart.
    # Each solution's solx blocking constraint is at the top level and the resumption
    # nogoods are derived at level 0, so a restart can neither log a solution twice (the
    # second solx would not verify) nor lose one (the final enumeration rup would not).
    # Each of these restarts or changes stage after solutions have already been logged:
    # three restarts on trident, two on the loopy small/large (--no-nds as above).
    gss_add_proof_test(proof_count_restarts ${SUB} --count-solutions --restarts luby --luby-constant 1
        ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_count_restarts_loopy ${SUB} --no-nds --count-solutions
        --restarts geometric --geometric-constant 1 --geometric-multiplier 1
        --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    gss_add_proof_test(proof_count_staged ${SUB} --count-solutions --staged --staged-first-round-backtracks 1
        ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_count_staged_loopy ${SUB} --no-nds --count-solutions --staged --staged-first-round-backtracks 1
        --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)

    # Local injectivity: the neighbourhood-injectivity encoding + the degree and NDS
    # pigeonholes using it. Currently requires --no-supplementals (the supplemental-graph
    # derivations still need locally-injective variants). Loopless and loopy (small/large
    # have a self-loop, exercising the closed-neighbourhood form).
    gss_add_proof_test(proof_locally_injective_unsat ${SUB_MIN}
        --locally-injective --format lad ${GSS_INSTANCES}/star5.lad ${GSS_INSTANCES}/path5.lad)
    gss_add_proof_test(proof_locally_injective_count ${SUB_MIN}
        --locally-injective --count-solutions ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_locally_injective_loopy ${SUB_MIN}
        --locally-injective --count-solutions --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    # NDS pigeonhole under local injectivity: --no-supplementals keeps NDS on, so the
    # "injectivity in the square" step sums the neighbourhood-injectivity (@linj)
    # constraints in place of the global ones (trident -> longtrident fires it for the
    # degree-2 vertex).
    gss_add_proof_test(proof_locally_injective_nds ${SUB} --no-supplementals
        --locally-injective --count-solutions ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    # Exact-path (distance-2) supplemental graphs under local injectivity: the
    # create_exact_path_graphs derivation sums @linj in place of the global injectivity,
    # both to drop the "q maps to t" term (site 1) and in the insufficient-paths pigeonhole
    # (site 2). This instance is dense enough to fire site 2 (a g>=2 exact-path graph with a
    # target vertex sharing too few common neighbours).
    gss_add_proof_test(proof_locally_injective_supplementals ${SUB} --no-nds --format csv
        --locally-injective --count-solutions
        ${GSS_INSTANCES}/li_exact_path_pattern.csv ${GSS_INSTANCES}/li_exact_path_target.csv)
    # Induced non-edge under local injectivity: two non-adjacent pattern vertices may both
    # map to the same loopless target (it is not adjacent to itself, so the non-edge is
    # preserved), which needs the target kept in the induced non-edge's permitted set. Two
    # edgeless vertices into two edgeless vertices -> all 4 mappings, including the two that
    # share a target.
    gss_add_proof_test(proof_locally_injective_induced ${SUB_MIN} --format lad
        --locally-injective --induced --count-solutions
        ${GSS_INSTANCES}/two_isolated.lad ${GSS_INSTANCES}/two_isolated_target.lad)

    # --- Preprocessing / supplemental-graph proofs (loopless) ---
    # supplemental (exact-path) graphs: create_exact_path_graphs derivations.
    gss_add_proof_test(proof_supplementals ${SUB} --no-nds
        ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    # distance-3 filtering: create_distance3_graphs derivations.
    gss_add_proof_test(proof_distance3 ${SUB} --no-nds --distance3
        ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    # neighbourhood degree sequences: incompatible_by_nds derivations.
    gss_add_proof_test(proof_nds ${SUB} --no-supplementals
        ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    # ... into a target with a self-loop on a neighbour of a vertex whose NDS fails. The
    # filter's sequences leave loops out of the degrees; the proof once ordered the
    # neighbours by their rows' counts, which include them, and so cited eliminations that
    # had never been made.
    gss_add_proof_test(proof_nds_loopy ${SUB} --no-supplementals --format lad
        ${GSS_INSTANCES}/nds_loopy_pattern.lad ${GSS_INSTANCES}/nds_loopy_target.lad)
    gss_add_proof_test(proof_count_nds_loopy ${SUB} --count-solutions --format lad
        ${GSS_INSTANCES}/nds_loopy_pattern.lad ${GSS_INSTANCES}/nds_loopy_target.lad)
    # clique-size constraints, then the clique-size argument that eliminates an
    # assignment (K4 has a triangle in each neighbourhood; K3,3 is triangle-free, so
    # degree passes but the clique bound fires): the hom-clique proof.
    gss_add_proof_test(proof_cliques ${SUB} --no-supplementals --no-nds --cliques
        ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_hom_clique ${SUB} --no-supplementals --no-nds --cliques
        --format lad ${GSS_INSTANCES}/k4.lad ${GSS_INSTANCES}/k33.lad)
    # The hom-clique colour bound with a colour class of one target vertex (#143): pattern
    # v0's neighbourhood is a triangle, and the neighbours of target v1 (v0, v2, v3) colour
    # with two classes, one of them a single vertex, whose at-most-one must be derived too.
    gss_add_proof_test(proof_hom_clique_singleton_class ${SUB} --no-supplementals --no-nds --cliques
        --format csv ${GSS_INSTANCES}/clique_singleton_pattern.csv ${GSS_INSTANCES}/clique_singleton_target.csv)
    # a pattern vertex whose degree exceeds every target's: domain empties at init.
    gss_add_proof_test(proof_empty_domain ${SUB_MIN}
        --format lad ${GSS_INSTANCES}/star5.lad ${GSS_INSTANCES}/path5.lad)
    # verbose proof comments (show_domains / propagated).
    gss_add_proof_test(proof_verbose ${SUB_MIN} --verbose-proofs
        ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    # dom/wdeg branching and value saving change only the search order, so the same
    # derivations must verify whatever order they arrive in: a refutation with restarts
    # (restart nogoods feed the weights) and a count without. Both are on by default when
    # deciding (value saving is off by default when counting), so these spell them out, and
    # the dom tests keep the older smallest-domain-first ordering covered.
    gss_add_proof_test(proof_domwdeg_value_saving_unsat ${SUB} --restarts luby --luby-constant 2
        --variable-ordering domwdeg --value-saving --format csv
        ${GSS_INSTANCES}/restarts_unsat_pattern.csv ${GSS_INSTANCES}/restarts_unsat_target.csv)
    gss_add_proof_test(proof_domwdeg_value_saving_count ${SUB} --restarts none
        --variable-ordering domwdeg --value-saving --count-solutions ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_dom_unsat ${SUB} --restarts luby --luby-constant 2
        --variable-ordering dom --no-value-saving --format csv
        ${GSS_INSTANCES}/restarts_unsat_pattern.csv ${GSS_INSTANCES}/restarts_unsat_target.csv)
    gss_add_proof_test(proof_dom_count ${SUB} --variable-ordering dom --count-solutions
        ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)

    # The branching lists change only the search order too.
    gss_add_proof_test(proof_branching_lists ${SUB} --count-solutions
        --branch-first-on b,a --branch-assigning-first 5,2 ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)

    # --- Assumptions ---
    # Each is an unchecked assertion at the top of the proof, so VeriPB must say that the
    # conclusion is under assertions. One that leaves some solutions, one that leaves none,
    # and two that contradict one another. The triangle into k4.lad would go to the clique
    # solver if it were not for the assumption, and the non-injective mapping would go to the
    # target's loop.
    gss_add_proof_test(proof_assume_count ${SUB} --count-solutions
        --assume b=2 ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_assume_unsat ${SUB}
        --assume e=2 ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_assume_contradictory ${SUB}
        --assume b=2,b=9 ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)
    gss_add_proof_test(proof_assume_clique_pattern glasgow_subgraph_solver
        --assume 0=3 --format lad ${GSS_INSTANCES}/triangle.lad ${GSS_INSTANCES}/k4.lad)
    gss_add_proof_test(proof_assume_noninjective_loop glasgow_subgraph_solver --noninjective
        --assume 0=0 --format lad ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    gss_add_proof_test(proof_assume_staged ${SUB} --count-solutions --staged --staged-first-round-backtracks 1
        --assume b=2 ${GSS_INSTANCES}/trident.csv ${GSS_INSTANCES}/longtrident.csv)

    # --- The clique-detection shortcut ---
    # A clique pattern goes to the clique solver, whose proof runs over "target vertex is
    # used" variables tied to the assignment variables (prepare_clique_shortcut). K3 into
    # K3,3 is refuted by the root colour bound; under non-injective and locally injective
    # mappings the "at most one pattern vertex per target" the reification needs is not in
    # the model and has to be derived. The two clique_branching targets make the clique
    # solver branch, so the backtrack nogoods need the non-edges derived before each branch
    # (Proof::clique_branching_on); both fail without that. large has a self-loop.
    gss_add_proof_test(proof_clique_shortcut_unsat glasgow_subgraph_solver
        --format lad ${GSS_INSTANCES}/triangle.lad ${GSS_INSTANCES}/k33.lad)
    gss_add_proof_test(proof_clique_shortcut_noninjective glasgow_subgraph_solver --noninjective
        --format lad ${GSS_INSTANCES}/triangle.lad ${GSS_INSTANCES}/k33.lad)
    gss_add_proof_test(proof_clique_shortcut_locally_injective glasgow_subgraph_solver --locally-injective
        --format lad ${GSS_INSTANCES}/triangle.lad ${GSS_INSTANCES}/k33.lad)
    gss_add_proof_test(proof_clique_shortcut_induced glasgow_subgraph_solver --induced
        --format lad ${GSS_INSTANCES}/triangle.lad ${GSS_INSTANCES}/k33.lad)
    gss_add_proof_test(proof_clique_shortcut_sat glasgow_subgraph_solver
        --format lad ${GSS_INSTANCES}/triangle.lad ${GSS_INSTANCES}/k4.lad)
    gss_add_proof_test(proof_clique_shortcut_loopy glasgow_subgraph_solver
        --format lad ${GSS_INSTANCES}/k4.lad ${GSS_INSTANCES}/large)
    # Peeling the target to its (k-1)-core before the clique solver: clique_peel has a chain
    # of low-degree vertices to remove one after another, so each removal leans on the
    # earlier ones, and clique_peel_loopy has loops on removed vertices, which leave a stray
    # term the injectivity constraint has to cancel.
    gss_add_proof_test(proof_clique_shortcut_peel glasgow_subgraph_solver
        --format lad ${GSS_INSTANCES}/k4.lad ${GSS_INSTANCES}/clique_peel.lad)
    gss_add_proof_test(proof_clique_shortcut_peel_noninjective glasgow_subgraph_solver --noninjective
        --format lad ${GSS_INSTANCES}/k4.lad ${GSS_INSTANCES}/clique_peel.lad)
    gss_add_proof_test(proof_clique_shortcut_peel_loopy glasgow_subgraph_solver
        --format lad ${GSS_INSTANCES}/triangle.lad ${GSS_INSTANCES}/clique_peel_loopy.lad)
    gss_add_proof_test(proof_clique_shortcut_branching_unsat glasgow_subgraph_solver
        --format lad ${GSS_INSTANCES}/k5.lad ${GSS_INSTANCES}/clique_branching_unsat.lad)
    gss_add_proof_test(proof_clique_shortcut_branching_sat glasgow_subgraph_solver
        --format lad ${GSS_INSTANCES}/k4.lad ${GSS_INSTANCES}/clique_branching_sat.lad)

    # --- Clique and common-subgraph solver proofs (optimisation, BOUNDS) ---
    gss_add_proof_test(proof_clique glasgow_clique_solver ${GSS_INSTANCES}/clique.clq)
    # The branching-set filters: --filter recolour exercises the recolouring path, and
    # --filter infra-chromatic additionally finds an inconsistent triple, which is the only
    # thing that drives the conflict half of Proof::colour_bound. clique.clq is too small to
    # make either fire (both give the same search as no filter at all), hence the dedicated
    # instance -- the smallest random graph found that produces a conflict.
    gss_add_proof_test(proof_clique_recolour glasgow_clique_solver --filter recolour
        --format csv ${GSS_INSTANCES}/clique_filter.csv)
    gss_add_proof_test(proof_clique_infra_chromatic glasgow_clique_solver --filter infra-chromatic
        --format csv ${GSS_INSTANCES}/clique_filter.csv)
    gss_add_proof_test(proof_mcs glasgow_common_subgraph_solver
        ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    gss_add_proof_test(proof_mcs_connected glasgow_common_subgraph_solver --connected
        ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)
    gss_add_proof_test(proof_mcs_clique glasgow_common_subgraph_solver --clique
        ${GSS_INSTANCES}/small ${GSS_INSTANCES}/large)

    # Counting by splitting into components inside the search, with a statement and its
    # proof (dev_docs/split-counting.md): counts, statements and proofs on random sparse
    # patterns, two fixed instances that need the footprint lemmas, and the worked example.
    add_test(NAME split_proof_sweep
        COMMAND ${CMAKE_SOURCE_DIR}/test-instances/split_proof_sweep.bash
            $<TARGET_FILE:glasgow_subgraph_solver> ${VERIPB_EXECUTABLE}
            $<TARGET_FILE:count_statement> ${CMAKE_CURRENT_BINARY_DIR}/split_proof_sweep)

    # Randomised proof sweep: generate random instances and check the proof verifies
    # on each, across decision/induced/counting combinations. Catches proof-logging
    # bugs that fixed instances miss; complements the in-process correctness oracle in
    # random_homomorphism_test.
    add_test(NAME proof_random_sweep
        COMMAND ${CMAKE_SOURCE_DIR}/test-instances/random_proof_sweep.bash
            $<TARGET_FILE:glasgow_subgraph_solver> ${VERIPB_EXECUTABLE}
            $<TARGET_FILE:create_random_graph> ${CMAKE_CURRENT_BINARY_DIR})

    # Graphlet supplemental graphs (dev_docs/graphlet-supplementals.md): every relation, and
    # sampled selection, on random loopless and loopy instances, plain, induced, counting and
    # staged, each proof checked and each answer compared with a run without them; and the
    # directed refusal.
    add_test(NAME graphlet_proof_sweep
        COMMAND ${CMAKE_SOURCE_DIR}/test-instances/graphlet_proof_sweep.bash
            $<TARGET_FILE:glasgow_subgraph_solver> ${VERIPB_EXECUTABLE}
            $<TARGET_FILE:create_random_graph> ${CMAKE_CURRENT_BINARY_DIR}/graphlet_proof_sweep)

    # End-to-end verified-pipeline tests through the CakePB checker. Only registered
    # when cake_pb_iso was found (see CAKE_PB_ISO_EXECUTABLE in the top-level
    # CMakeLists); a checkout without it just skips these. The pipeline checks the
    # solver's proof against cake's own (formally verified) OPB encoding.
    if(CAKE_PB_ISO_EXECUTABLE)
        set(GSS_CAKE_RUNNER ${CMAKE_SOURCE_DIR}/test-instances/verify_cake_pipeline.bash)
        function(gss_add_cake_test name pat tgt)
            add_test(NAME ${name}
                COMMAND ${GSS_CAKE_RUNNER}
                    $<TARGET_FILE:glasgow_subgraph_solver> ${VERIPB_EXECUTABLE} ${CAKE_PB_ISO_EXECUTABLE}
                    ${CMAKE_CURRENT_BINARY_DIR} ${name}
                    ${GSS_INSTANCES}/${pat} ${GSS_INSTANCES}/${tgt} -- ${ARGN})
        endfunction()

        # decision and enumeration of a triangle into a triangle (6 isomorphisms)
        gss_add_cake_test(cake_decision triangle.lad triangle.lad)
        gss_add_cake_test(cake_count triangle.lad triangle.lad --count-solutions)
        # complete enumeration of zero solutions (no triangle in a path)
        gss_add_cake_test(cake_unsat triangle.lad path4.lad --count-solutions)
        # loop->loop mapping, checked end to end by the verified pipeline
        gss_add_cake_test(cake_loop_decision loop_vertex.lad loop_target.lad --no-supplementals)
        gss_add_cake_test(cake_loop_count loop_vertex.lad loop_target.lad --no-supplementals --count-solutions)
        # loops together with supplemental graphs (issue #56): the loop-cancelled
        # adjacency derivations are checked against cake's own OPB encoding too.
        gss_add_cake_test(cake_loop_supplementals small large --no-nds)
        gss_add_cake_test(cake_loop_supplementals_count small large --no-nds --count-solutions)
    endif()
endif()
