#!/bin/bash
# Check proofs that use the symmetries of the pattern, the target, or both (see "Proofs" in
# dev_docs/symmetry-handling.md): on hand-built instances with known answers, and on random ones
# where at least the graph whose symmetries are used has one.
#
# A small instance can often be refuted without any of its dominance steps, so that they verify
# says little. So each hand-built instance that is marked as needing them is also checked with
# its dominance steps replaced by rup, and with the permutations taken out of their witnesses,
# and both of those must be rejected.
#
# Usage:
#   symmetry_proof_sweep.bash <solver> <veripb> <create_random_graph> <workdir>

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
with_images=0

verifies() {
    "${veripb}" "$1" "$2" 2>&1 | grep -q '^s VERIFIED'
}

# check <name> <pattern> <target> <options>: sets status, and images to the number of dominance steps
check() {
    local name="$1" pat="$2" tgt="$3" opts="$4"
    checked=$((checked + 1))
    proof="${workdir}/symmetry_${name}"
    status="failed"
    images=0
    # shellcheck disable=SC2086
    if ! "${solver}" --format csv --no-clique-detection ${opts} --prove "${proof}" "${pat}" "${tgt}" > "${proof}.log" 2>&1; then
        echo "${name}, opts '${opts}': solver failed" 1>&2
        cat "${proof}.log" 1>&2
        fails=$((fails + 1))
        return
    fi
    status=$(sed -n 's/^status = //p' "${proof}.log")
    images=$(grep -c '^dom ' "${proof}.pbp")
    [ "${images}" -gt 0 ] && with_images=$((with_images + 1))
    if ! verifies "${proof}.opb" "${proof}.pbp"; then
        echo "${name}, opts '${opts}': proof did NOT verify" 1>&2
        "${veripb}" "${proof}.opb" "${proof}.pbp" 2>&1 | tail -4 1>&2
        fails=$((fails + 1))
    fi
    if [ -e "${proof}.pbp.steps" ]; then
        echo "${name}, opts '${opts}': left its steps file behind" 1>&2
        fails=$((fails + 1))
    fi
}

# --- Hand-built instances ---

complete_bipartite() { # sizes, joined with ","
    for ((i = 0; i < $1; ++i)); do for ((j = 0; j < $2; ++j)); do echo "l$i,r$j"; done; done
}
matching() { for ((i = 0; i < $1; ++i)); do echo "a$i,b$i"; done; }
cycle() { for ((i = 0; i < $1; ++i)); do echo "c$i$2c$((($i + 1) % $1))"; done; }
isolated() { for ((i = 0; i < $1; ++i)); do echo "i$i,"; done; }
star_of_paths() { for ((i = 0; i < $1; ++i)); do echo "h,m$i"; echo "m$i,e$i"; done; }
petersen() { # with this between the ends of each edge, where "<" is ">" the other way round
    local i sep="$1"
    for ((i = 0; i < 5; ++i)); do
        for edge in "u$i u$(((i + 1) % 5))" "u$i w$i" "w$i w$(((i + 2) % 5))"; do
            # shellcheck disable=SC2086
            set -- ${edge}
            if [ "${sep}" = "<" ]; then echo "$2>$1"; else echo "$1${sep}$2"; fi
        done
    done
}

# symmetry_options <pattern, target or both> <delete or skip> <exact or generators>
symmetry_options() {
    local graph
    for graph in pattern target; do
        if [ "$1" = "${graph}" ] || [ "$1" = "both" ]; then
            echo "--${graph}-symmetries $2 --${graph}-stabilisers $3"
        fi
    done | tr '\n' ' '
}

# hand_built <name> <expected status> <needs dominance: yes, or -> <options> [<whose symmetries>...],
# with the graphs in ${workdir}/p.csv and t.csv. If it does not say whose, each and both.
hand_built() {
    local name="$1" expected="$2" needs="$3" opts="$4" symmetries stabilisers whose
    shift 4
    [ "$#" -eq 0 ] && set -- pattern target both
    for whose in "$@"; do
        for symmetries in delete skip; do
            for stabilisers in exact generators; do
                check "${name}_${whose}_${symmetries}_${stabilisers}" "${workdir}/p.csv" "${workdir}/t.csv" \
                    "--no-supplementals --no-nds $(symmetry_options "${whose}" "${symmetries}" "${stabilisers}") ${opts}"
                local which="${name}, ${whose} ${symmetries} ${stabilisers}"
                if [ "${status}" != "${expected}" ]; then
                    echo "${which}: expected ${expected}, got ${status}" 1>&2
                    fails=$((fails + 1))
                fi
                if [ "${images}" -eq 0 ]; then
                    echo "${which}: no image was excluded, so this tests nothing" 1>&2
                    fails=$((fails + 1))
                fi
                if [ "${needs}" = "yes" ]; then
                    sed -e '/^dom /{s/^dom/rup/;s/ : .*$/ ;/}' "${proof}.pbp" > "${proof}.rup.pbp"
                    sed -E '/^dom /s/ x[^ ]+ -> x[^ ]+//g' "${proof}.pbp" > "${proof}.identity.pbp"
                    for damaged in rup identity; do
                        if verifies "${proof}.opb" "${proof}.${damaged}.pbp"; then
                            echo "${which}: still verifies with ${damaged} in place of its witnesses" 1>&2
                            fails=$((fails + 1))
                        fi
                    done
                fi
            done
        done
    done
}

# interchangeable parts: four disjoint edges, where at most three fit
matching 4 > "${workdir}/p.csv"
complete_bipartite 3 6 > "${workdir}/t.csv"
hand_built matching false yes ""
hand_built matching_restarts false yes "--restarts luby --luby-constant 1"
hand_built matching_staged false yes "--staged --staged-first-round-backtracks 3"

# the same, with loops everywhere
(matching 4; for v in a b; do for i in 0 1 2 3; do echo "$v$i,$v$i"; done; done) > "${workdir}/p.csv"
(complete_bipartite 3 6; for i in 0 1 2; do echo "l$i,l$i"; done; for i in 0 1 2 3 4 5; do echo "r$i,r$i"; done) > "${workdir}/t.csv"
hand_built loopy_matching false yes ""

# rotations and reflections, whose stabilisers are not trivial until two vertices are fixed: the
# Petersen graph has cycles of every length from five to nine apart from seven
cycle 7 , > "${workdir}/p.csv"
petersen , > "${workdir}/t.csv"
hand_built seven_cycle false yes ""
hand_built seven_cycle_induced false yes "--induced"
hand_built seven_cycle_locally_injective false yes "--locally-injective"

# rotations only
cycle 7 ">" > "${workdir}/p.csv"
(petersen ">"; petersen "<") > "${workdir}/t.csv"
hand_built directed_seven_cycle false yes ""

# a larger group, where vertices can share an image: the Petersen graph does not map to a
# five-cycle, although it has plenty of them
petersen , > "${workdir}/p.csv"
cycle 5 , > "${workdir}/t.csv"
hand_built petersen_noninjective false yes "--noninjective"

# a wreath product: each leg moves with what hangs from it
star_of_paths 4 > "${workdir}/p.csv"
complete_bipartite 3 8 > "${workdir}/t.csv"
hand_built star_of_paths false yes ""
complete_bipartite 4 8 > "${workdir}/t.csv"
hand_built star_of_paths_satisfiable true - ""

# only the target has symmetries: a seven-cycle again, with a tail of one vertex beside one of two
(cycle 7 ,; echo c0,x; echo c1,y; echo y,z) > "${workdir}/p.csv"
petersen , > "${workdir}/t.csv"
hand_built tailed_seven_cycle false yes "" target both

# independent sets, induced
isolated 4 > "${workdir}/p.csv"
cycle 7 , > "${workdir}/t.csv"
hand_built independent_set false yes "--induced"

# --- Random instances ---

for family in "" "--loops 0.3" "--directed" "--directed --loops 0.3"; do
    density=0.35
    [[ "${family}" == *--directed* ]] && density=0.2
    for seed in $(seq 1 12); do
        pat="${workdir}/symmetry_pattern.csv"
        tgt="${workdir}/symmetry_target.csv"
        # shellcheck disable=SC2086
        "${crg}" --symmetric --seed "${seed}" ${family} 6 "${density}" > "${pat}"
        # the target is larger, since some equal-size induced directed refutations are not proved
        # shellcheck disable=SC2086
        "${crg}" --symmetric --seed "$((seed + 100))" ${family} 9 0.5 > "${tgt}"
        for opts in "" "--induced" "--locally-injective" "--noninjective" "--locally-injective --induced" \
                "--no-supplementals --no-nds" "--no-supplementals --no-nds --induced" "--distance3 --cliques" \
                "--no-supplementals --no-nds --noninjective --induced" \
                "--no-supplementals --no-nds --restarts geometric --geometric-constant 1 --geometric-multiplier 1" \
                "--induced --restarts luby --luby-constant 1" \
                "--no-supplementals --no-nds --variable-ordering dom --no-value-saving" \
                "--staged --staged-first-round-backtracks 2" "--induced --staged --staged-first-round-backtracks 2"; do
            symmetries=delete
            stabilisers=exact
            [ $(((checked + seed) % 3)) -eq 0 ] && symmetries=skip
            [ $(((checked + seed) % 2)) -eq 0 ] && stabilisers=generators
            whose=pattern
            [ $(((checked / 2) % 3)) -eq 0 ] && whose=target
            [ $(((checked / 2) % 3)) -eq 1 ] && whose=both
            check "random" "${pat}" "${tgt}" "${opts} $(symmetry_options "${whose}" "${symmetries}" "${stabilisers}")"
            # say which it was
            [ "${status}" = "failed" ] && echo "... with family '${family}', seed ${seed}" 1>&2
        done
    done
done

echo "checked ${checked} proofs, ${with_images} with excluded images, ${fails} failure(s)"
if [ "${with_images}" -lt 200 ]; then
    echo "too few of them excluded anything" 1>&2
    exit 1
fi
[ "${fails}" -eq 0 ]
