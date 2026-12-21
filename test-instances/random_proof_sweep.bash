#!/bin/bash
# Generate random instances and check that the solver's proof verifies on each,
# across a spread of graph structures and option combinations. This catches
# proof-logging bugs that the fixed instances miss -- both loopless and loopy
# instances are swept, since loops + supplemental graphs (issue #56) only break on
# certain structures. Correctness of the *counts* is checked separately and
# in-process by random_homomorphism_test.
#
# Deterministic: create_random_graph is seeded, and the solver's restarts are driven by
# backtrack counts and seeded value ordering, so every proof is reproducible.
#
# Usage:
#   random_proof_sweep.bash <solver> <veripb> <create_random_graph> <workdir>
#
# Exits 0 iff every generated proof verifies. Also records per-instance proof-size
# metrics (supplemental-graph count, OPB/PBP line counts, solution count) as a TSV at
# $RPS_METRICS (default <workdir>/proof_sweep_metrics.tsv), for the solve-pipeline
# refactor baseline; see dev_docs/preprocessor-refactor.md and proof_metrics.bash.

set -u

if [ "$#" -ne 4 ]; then
    echo "usage: $0 <solver> <veripb> <create_random_graph> <workdir>" 1>&2
    exit 2
fi

solver="$1"
veripb="$2"
crg="$3"
workdir="$4"

fails=0
checked=0

# Per-instance proof-size metrics for the solve-pipeline refactor baseline (see
# dev_docs/preprocessor-refactor.md and proof_metrics.bash). Written as a TSV; the path
# can be overridden with $RPS_METRICS.
metrics="${RPS_METRICS:-${workdir}/proof_sweep_metrics.tsv}"
printf 'family\tseed\topts\tshape_graphs\topb_lines\tpbp_lines\tsolutions\tverify\n' > "${metrics}"
total_opb=0
total_pbp=0
recorded=0

# Four families: loopless (no --loops) and loopy (--loops), each undirected and directed.
# Supplemental graphs are on by default in all of them, so the exact-path / distance-3 /
# degree / NDS derivations are exercised, and the loopy families additionally drive the
# loop-cancellation path (issue #56). The directed families drive the in-edge adjacency
# rows and the direction-aware supplemental derivations (#129, #130). Each uses the same
# option spread.
for loops in "" "--loops 0.3" "--directed" "--directed --loops 0.3"; do
    for seed in $(seq 1 8); do
        pat="${workdir}/rps_pattern_${seed}.csv"
        tgt="${workdir}/rps_target_${seed}.csv"
        # shellcheck disable=SC2086
        "${crg}" --seed "${seed}" ${loops} 5 0.5 > "${pat}"
        # shellcheck disable=SC2086
        "${crg}" --seed "$((seed + 100))" ${loops} 8 0.45 > "${tgt}"

        # Local injectivity uses the neighbourhood-injectivity encoding and the degree, NDS
        # and exact-path (distance-2 supplemental) derivations built on it. On loopless
        # instances all of these fire (the exact-path arms exercise create_exact_path_graphs
        # with @linj); on loopy instances the degree/NDS/supplemental filters are disabled
        # (issue #58), so those arms mainly exercise the encoding and counting.
        #
        # Non-injective decision on a loopy target concludes in TargetLoopShortcutStep without
        # searching, and once wrote an empty proof for it; counting skips that shortcut, so the
        # second arm exercises non-injective search proper.
        #
        # The --cliques arms drive the hom-clique colour bound, including colour classes of a
        # single target vertex (#143), and --cliques-on-supplementals its supplemental-graph form.
        #
        # The other arms use the default search (dom/wdeg, with value saving when deciding);
        # the --variable-ordering dom arms keep the older smallest-domain-first ordering covered.
        #
        # The --assume arms assert one or two assignments, different ones for each seed, some of
        # which no solution has; the one with a second value for the same vertex contradicts
        # itself for most seeds. VeriPB says that such a conclusion is under assertions.
        assume1="--assume v$((seed % 5))=v$((seed % 8))"
        assume2="--assume v$((seed % 5))=v$((seed % 8)),v$(((seed + 2) % 5))=v$(((seed + 3) % 8))"
        for opts in "" "--induced" "--count-solutions" "--induced --count-solutions" "--distance3" \
                "--locally-injective" "--locally-injective --count-solutions" "--locally-injective --induced --count-solutions" \
                "--noninjective" "--noninjective --count-solutions" \
                "--cliques" "--cliques --induced --count-solutions" "--cliques --cliques-on-supplementals" \
                "--cliques --locally-injective --count-solutions" "--cliques --noninjective --count-solutions" \
                "--variable-ordering dom --no-value-saving" "--variable-ordering dom --count-solutions" \
                "${assume1}" "${assume1} --count-solutions" "${assume2} --count-solutions" \
                "${assume1} --induced --count-solutions" "${assume2} --distance3 --cliques --count-solutions" \
                "${assume1} --locally-injective --count-solutions" "${assume2} --noninjective --count-solutions" \
                "${assume1} --noninjective" "${assume1} --assume v$((seed % 5))=v7 --count-solutions" \
                "--count-solutions --branch-first-on v3,v1 --branch-assigning-first v5,v2"; do
            checked=$((checked + 1))
            expected="VERIFIED"; [[ "${opts}" == *--assume* ]] && expected="UNDER ASSERTIONS"
            proof="${workdir}/rps_proof_${seed}_${checked}"

            # shellcheck disable=SC2086
            if ! "${solver}" --format csv --no-clique-detection ${opts} --prove "${proof}" \
                    "${pat}" "${tgt}" > "${proof}.log" 2>&1; then
                echo "loops='${loops}' seed ${seed}, opts '${opts}': solver failed" 1>&2
                cat "${proof}.log" 1>&2
                fails=$((fails + 1))
                continue
            fi

            verify=ok
            if ! "${veripb}" "${proof}.opb" "${proof}.pbp" 2>&1 | grep -q "^s ${expected}"; then
                echo "loops='${loops}' seed ${seed}, opts '${opts}': proof did NOT verify" 1>&2
                "${veripb}" "${proof}.opb" "${proof}.pbp" 2>&1 | tail -4 1>&2
                fails=$((fails + 1))
                verify=FAIL
            fi

            # record proof-size metrics (see proof_metrics.bash for the fixed-instance baseline)
            family="loopless"; [[ "${loops}" == *--loops* ]] && family="loopy"
            [[ "${loops}" == *--directed* ]] && family="directed-${family}"
            opb_lines=$(wc -l < "${proof}.opb")
            pbp_lines=$(wc -l < "${proof}.pbp")
            shape=$(sed -n 's/^shape_graphs = //p' "${proof}.log"); shape="${shape:-NA}"
            sols=$(sed -n 's/^solution_count = //p' "${proof}.log")
            [ -z "${sols}" ] && sols=$(sed -n 's/^status = //p' "${proof}.log")
            sols="${sols:-NA}"
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "${family}" "${seed}" "${opts:-none}" "${shape}" "${opb_lines}" "${pbp_lines}" "${sols}" "${verify}" \
                >> "${metrics}"
            total_opb=$((total_opb + opb_lines))
            total_pbp=$((total_pbp + pbp_lines))
            recorded=$((recorded + 1))
        done

        # Staged solving (Phase 6): cheap filtering first, supplemental graphs built only if a
        # first bounded search round does not conclude. A tiny first-round budget forces the
        # Stage-1 -> Stage-2 transition on most of these instances, so the mid-proof
        # supplemental derivation (at the level-0 restart boundary) is verified here; instances
        # that conclude in Stage 1 exercise the no-supplemental, smaller-proof path. The
        # transition is a restart, so the counting arms check that an enumeration proof
        # survives one, as do the arms that count under a restart schedule: a restart after
        # every backtrack (geometric 1 x 1) or Luby with unit 1, mostly mid-enumeration, the
        # latter also with value saving (off by default when counting).
        for opts in "--staged" "${assume1} --staged" "${assume1} --staged --count-solutions" \
                "${assume1} --count-solutions --restarts geometric --geometric-constant 1 --geometric-multiplier 1" \
                "--induced --staged" "--staged --count-solutions" "--induced --staged --count-solutions" \
                "--count-solutions --restarts geometric --geometric-constant 1 --geometric-multiplier 1" \
                "--induced --count-solutions --restarts luby --luby-constant 1" \
                "--count-solutions --restarts luby --luby-constant 1 --value-saving"; do
            checked=$((checked + 1))
            proof="${workdir}/rps_proof_${seed}_${checked}"
            expected="VERIFIED"; [[ "${opts}" == *--assume* ]] && expected="UNDER ASSERTIONS"
            budget=""; [[ "${opts}" == *--staged* ]] && budget="--staged-first-round-backtracks 2"

            # shellcheck disable=SC2086
            if ! "${solver}" --format csv --no-clique-detection ${opts} ${budget} --prove "${proof}" \
                    "${pat}" "${tgt}" > "${proof}.log" 2>&1; then
                echo "loops='${loops}' seed ${seed}, opts '${opts}': solver failed" 1>&2
                cat "${proof}.log" 1>&2
                fails=$((fails + 1))
                continue
            fi

            verify=ok
            if ! "${veripb}" "${proof}.opb" "${proof}.pbp" 2>&1 | grep -q "^s ${expected}"; then
                echo "loops='${loops}' seed ${seed}, opts '${opts}': proof did NOT verify" 1>&2
                "${veripb}" "${proof}.opb" "${proof}.pbp" 2>&1 | tail -4 1>&2
                fails=$((fails + 1))
                verify=FAIL
            fi

            family="staged"; [[ "${opts}" == *--staged* ]] || family="restarts"
            [[ "${loops}" == *--loops* ]] && family="${family}-loopy"
            [[ "${loops}" == *--directed* ]] && family="directed-${family}"
            opb_lines=$(wc -l < "${proof}.opb")
            pbp_lines=$(wc -l < "${proof}.pbp")
            shape=$(sed -n 's/^shape_graphs = //p' "${proof}.log"); shape="${shape:-NA}"
            sols=$(sed -n 's/^solution_count = //p' "${proof}.log")
            [ -z "${sols}" ] && sols=$(sed -n 's/^status = //p' "${proof}.log")
            sols="${sols:-NA}"
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "${family}" "${seed}" "${opts:-none}" "${shape}" "${opb_lines}" "${pbp_lines}" "${sols}" "${verify}" \
                >> "${metrics}"
            total_opb=$((total_opb + opb_lines))
            total_pbp=$((total_pbp + pbp_lines))
            recorded=$((recorded + 1))
        done
    done
done

echo "checked ${checked} random proofs, ${fails} failure(s)"
echo "metrics: ${recorded} rows -> ${metrics} (total opb_lines=${total_opb}, pbp_lines=${total_pbp})"
[ "${fails}" -eq 0 ]
