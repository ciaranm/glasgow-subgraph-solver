#!/bin/bash
# Proofs with graphlet supplemental graphs (dev_docs/graphlet-supplementals.md): random
# undirected instances, loopless and loopy, with every graphlet relation at thresholds 1 to 3
# (named with --graphlet-graph) and with sampled selection (--graphlets), in the plain,
# induced, counting and staged modes. Each proof must verify, and the answer must agree with
# a run without graphlet graphs. A graphlet graph's rows are only derived when the search
# uses them, so the sweep also insists that some rows were derived in each family, or it
# would be checking nothing. On directed instances, --graphlet-graph must be refused and
# --graphlets must build nothing and still verify.
#
# Usage:
#   graphlet_proof_sweep.bash <solver> <veripb> <create_random_graph> <workdir>
#
# Exits 0 iff all of that holds.

set -u

if [ "$#" -ne 4 ]; then
    echo "usage: $0 <solver> <veripb> <create_random_graph> <workdir>" 1>&2
    exit 2
fi

solver="$1"
veripb="$2"
crg="$3"
workdir="$4"
mkdir -p "${workdir}"

fails=0
checked=0

relations=(path3_E path3_N triangle_E star4_E star4_N path4_E path4_N paw_E paw_N cycle4_E cycle4_N diamond_E diamond_N K4_E)
modes=("" "--induced" "--count-solutions" "--induced --count-solutions" "--staged --staged-first-round-backtracks 1 --count-solutions")

answer() {
    local a
    a=$(sed -n 's/^solution_count = //p' "$1")
    [ -z "${a}" ] && a=$(sed -n 's/^status = //p' "$1")
    echo "${a}"
}

for family in loopless loopy; do
    loops=""; [ "${family}" = loopy ] && loops="--loops 0.3"
    rows_in_family=0
    for seed in $(seq 1 12); do
        pat="${workdir}/gps_pattern_${family}_${seed}.csv"
        tgt="${workdir}/gps_target_${family}_${seed}.csv"
        # shellcheck disable=SC2086
        "${crg}" --seed "${seed}" ${loops} 7 0.55 > "${pat}"
        # shellcheck disable=SC2086
        "${crg}" --seed "$((seed + 100))" ${loops} 12 0.4 > "${tgt}"

        # four runs per instance, cycling through the relations, thresholds and modes, and one
        # with sampled selection, sampling fewer vertices than there are
        for i in 0 1 2 3 4; do
            n=$(((seed - 1) * 5 + i))
            if [ "${i}" -eq 4 ]; then
                graphlet="--graphlets --graphlet-samples 4"
            else
                graphlet="--graphlet-graph ${relations[$((n % ${#relations[@]}))]}_c$((1 + n % 3))"
            fi
            mode="${modes[$((n % ${#modes[@]}))]}"
            opts="${graphlet} ${mode}"
            checked=$((checked + 1))
            proof="${workdir}/gps_proof_${family}_${seed}_${i}"

            # shellcheck disable=SC2086
            "${solver}" --format csv --no-clique-detection ${mode} "${pat}" "${tgt}" > "${proof}.base.log" 2>&1
            # shellcheck disable=SC2086
            if ! "${solver}" --format csv --no-clique-detection ${opts} --prove "${proof}" \
                    "${pat}" "${tgt}" > "${proof}.log" 2>&1; then
                echo "${family} seed ${seed}, opts '${opts}': solver failed" 1>&2
                cat "${proof}.log" 1>&2
                fails=$((fails + 1))
                continue
            fi
            if [ "$(answer "${proof}.log")" != "$(answer "${proof}.base.log")" ]; then
                echo "${family} seed ${seed}, opts '${opts}': answer $(answer "${proof}.log"), without graphlets $(answer "${proof}.base.log")" 1>&2
                fails=$((fails + 1))
            fi
            if ! "${veripb}" "${proof}.opb" "${proof}.pbp" 2>&1 | grep -q "^s VERIFIED"; then
                echo "${family} seed ${seed}, opts '${opts}': proof did NOT verify" 1>&2
                "${veripb}" "${proof}.opb" "${proof}.pbp" 2>&1 | tail -4 1>&2
                fails=$((fails + 1))
            fi
            rows_in_family=$((rows_in_family + $(grep -c "^% adjacency .* in graphlet graph " "${proof}.pbp")))
        done
    done
    echo "${family}: ${rows_in_family} graphlet rows derived"
    if [ "${rows_in_family}" -eq 0 ]; then
        echo "${family}: no graphlet rows were derived, so nothing was tested" 1>&2
        fails=$((fails + 1))
    fi
done

# Directed instances, on both sides and on one: refused when named, skipped when sampled.
for kind in both pattern target; do
    pat="${workdir}/gps_pattern_directed_${kind}.csv"
    tgt="${workdir}/gps_target_directed_${kind}.csv"
    pd=""; td=""
    [ "${kind}" != target ] && pd="--directed"
    [ "${kind}" != pattern ] && td="--directed"
    # shellcheck disable=SC2086
    "${crg}" --seed 5 ${pd} 6 0.4 > "${pat}"
    # shellcheck disable=SC2086
    "${crg}" --seed 105 ${td} 10 0.3 > "${tgt}"
    checked=$((checked + 2))
    if "${solver}" --format csv --graphlet-graph paw_E_c1 "${pat}" "${tgt}" > "${workdir}/gps_directed.log" 2>&1 ||
            ! grep -q "Graphlet graphs need" "${workdir}/gps_directed.log"; then
        echo "directed (${kind}): --graphlet-graph was not refused" 1>&2
        cat "${workdir}/gps_directed.log" 1>&2
        fails=$((fails + 1))
    fi
    proof="${workdir}/gps_proof_directed_${kind}"
    if ! "${solver}" --format csv --graphlets --count-solutions --prove "${proof}" "${pat}" "${tgt}" > "${proof}.log" 2>&1 ||
            grep -q "^graphlet_selected" "${proof}.log" ||
            ! "${veripb}" "${proof}.opb" "${proof}.pbp" 2>&1 | grep -q "^s VERIFIED"; then
        echo "directed (${kind}): --graphlets did not skip cleanly and verify" 1>&2
        cat "${proof}.log" 1>&2
        fails=$((fails + 1))
    fi
done

echo "${checked} graphlet proof checks, ${fails} failures"
[ "${fails}" -eq 0 ]
