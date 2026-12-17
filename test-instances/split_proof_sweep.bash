#!/bin/bash
# Generate random instances with sparse patterns, count them with --split-components while
# writing a counting statement and its proof, and check that:
#
#   - the count agrees with the plain solver's;
#   - count_statement agrees with both;
#   - VeriPB accepts the proof as showing that the solver's encoding is equienumerable
#     with count_statement's tagged formula (dev_docs/split-counting.md), or, when there
#     is no statement, as concluding that there are no solutions.
#
# Patterns have four to seven vertices and are sparse, so that the search often splits
# them, and targets have five to seven. A third of the instances have loops, and a third
# are non-injective. The bound on footprints cycles through 1, 4, 64 and a million, so
# that some splits are refused, some accepted with a small clash set, and some nested.
# Every other instance is also run staged, alternately with a first round of one backtrack
# and the default. That round does not split and gives up at its first solution, so it
# either concludes that there are none, which needs no statement, or hands over to a second
# round that splits as usual.
# Then four fixed instances from test-instances/split, described below.
# The instances come from awk's random numbers, so they may differ between awk
# implementations; every one of them is checked the same way.
#
# Usage:
#   split_proof_sweep.bash <solver> <veripb> <count_statement> <workdir>
#
# Exits 0 iff every instance passes.

set -u

if [ "$#" -ne 4 ]; then
    echo "usage: $0 <solver> <veripb> <count_statement> <workdir>" 1>&2
    exit 2
fi

solver="$1"
veripb="$2"
count_statement="$3"
workdir="$4"
mkdir -p "${workdir}" || exit 1

# awk -v seed=N -v which=pattern|target: one LAD graph
generate='
function graph(n, density, loops,    v, w) {
    for (v = 0; v < n; ++v) {
        for (w = v + 1; w < n; ++w)
            if (rand() < density) e[v, w] = 1;
        if (loops && rand() < 0.2) e[v, v] = 1;
    }
}
BEGIN {
    srand(seed);
    loops = (seed % 3 == 2);
    m = 4 + int(rand() * 4);
    pd = 0.1 + rand() * 0.25;
    n = 5 + int(rand() * 3);
    td = 0.3 + rand() * 0.55;
    if (which == "pattern") graph(m, pd, loops);
    else { graph(m, pd, 0); delete e; graph(n, td, loops); m = n }
    print m;
    for (v = 0; v < m; ++v) {
        line = ""; d = 0;
        for (w = 0; w < m; ++w)
            if (((v < w) && ((v, w) in e)) || ((w < v) && ((w, v) in e)) || ((v == w) && ((v, v) in e))) { line = line " " w; ++d }
        print d line;
    }
}'

fails=0
checked=0
splits=0
nested=0
staged_one=0
staged_two=0

# check <tag> <pattern> <target> <bound> [extra options...]
check() {
    local tag="$1" pat="$2" tgt="$3" bound="$4"
    shift 4
    local stmt="${workdir}/${tag}.stmt"
    local proof="${workdir}/${tag}"
    rm -f "${stmt}" "${proof}.opb" "${proof}.pbp" "${proof}.tagged.opb"
    checked=$((checked + 1))

    local want got out counted verified format=lad
    [[ "${pat}" == *.csv ]] && format=csv
    want=$("${solver}" --format "${format}" --count-solutions "$@" "${pat}" "${tgt}" | grep '^solution_count')
    out=$("${solver}" --format "${format}" --count-solutions --no-clique-detection "$@" --split-components "${bound}" --split-statement "${stmt}" \
        --prove "${proof}" "${pat}" "${tgt}" 2>&1)
    got=$(echo "${out}" | grep '^solution_count')
    if [ -z "${want}" ] || [ "${want}" != "${got}" ]; then
        echo "${tag}: counts differ: '${want}' and '${got}'"
        fails=$((fails + 1))
        return
    fi
    echo "${out}" | grep -q '^splits = [1-9]' && splits=$((splits + 1))
    echo "${out}" | grep -q '^nested_splits = [1-9]' && nested=$((nested + 1))
    echo "${out}" | grep -q '^staged_rounds = 1' && staged_one=$((staged_one + 1))
    echo "${out}" | grep -q '^staged_rounds = 2' && staged_two=$((staged_two + 1))

    if [ -s "${stmt}" ]; then
        counted=$("${count_statement}" "${stmt}" --opb "${proof}.tagged.opb" | grep '^count' | sed 's/count/solution_count/')
        if [ "${counted}" != "${want}" ]; then
            echo "${tag}: count_statement says '${counted}', not '${want}'"
            fails=$((fails + 1))
            return
        fi
        verified=$("${veripb}" --force-checked-deletion "${proof}.opb" "${proof}.pbp" "${proof}.tagged.opb" 2>&1 | grep '^s ')
        if ! echo "${verified}" | grep -q '^s VERIFIED OUTPUT EQUIENUMERABLE'; then
            echo "${tag}: the proof does not verify as equienumerable with the tagged formula"
            fails=$((fails + 1))
        fi
    else
        verified=$("${veripb}" --force-checked-deletion "${proof}.opb" "${proof}.pbp" 2>&1 | grep '^s ')
        if ! echo "${verified}" | grep -q '^s VERIFIED COMPLETE ENUMERATION OF 0 SOLUTIONS'; then
            echo "${tag}: no statement, but the proof does not conclude that there are no solutions"
            fails=$((fails + 1))
        fi
    fi
}

bounds=(1 4 64 1000000)
for seed in $(seq 1 150); do
    tag="sps_${seed}"
    pat="${workdir}/${tag}_pattern.lad"
    tgt="${workdir}/${tag}_target.lad"
    awk -v seed="${seed}" -v which=pattern "${generate}" > "${pat}"
    awk -v seed="${seed}" -v which=target "${generate}" > "${tgt}"
    injectivity=""
    [ $((seed % 3)) -eq 1 ] && injectivity="--noninjective"
    # shellcheck disable=SC2086
    check "${tag}" "${pat}" "${tgt}" "${bounds[$((seed % 4))]}" ${injectivity}
    if [ $((seed % 4)) -eq 0 ]; then
        # shellcheck disable=SC2086
        check "${tag}_staged" "${pat}" "${tgt}" "${bounds[$((seed % 4))]}" ${injectivity} --staged --staged-first-round-backtracks 1
    elif [ $((seed % 4)) -eq 2 ]; then
        # shellcheck disable=SC2086
        check "${tag}_staged" "${pat}" "${tgt}" "${bounds[$((seed % 4))]}" ${injectivity} --staged
    fi
done

# Fixed instances, from a larger random search, where a split's combining step rejects a
# pair of entries that are both disjunctions. Unit propagation cannot see from either
# entry's node alone where it puts the vertices they clash on, so these are the
# instances whose proofs need the footprint lemmas.
fixed="$(dirname "$0")/split"
for name in or_or_clash_1 or_or_clash_2; do
    check "${name}" "${fixed}/${name}_pattern.lad" "${fixed}/${name}_target.lad" 1000000
done

# A fixed instance, from a random search, where the last combining step has two free sets
# and rejects a pair because the second runs out of values while the first does not. The
# rejected pair has no distinct nodes, so its proof must use the second set alone.
check free_set_impossible "${fixed}/free_set_impossible_pattern.lad" "${fixed}/free_set_impossible_target.lad" 1000000

# Staged, with no solutions, so that the first round refutes it by search, without the
# supplemental graphs. With them, the instance is refuted before search.
check staged_k4_k33 "$(dirname "$0")/k4.lad" "$(dirname "$0")/k33.lad" 1000000 --staged

# Patterns with no vertices, whose one solution is the empty one.
printf '0\n' > "${workdir}/empty.lad"
printf '2\n1 1\n1 0\n' > "${workdir}/edge.lad"
check empty_into_empty "${workdir}/empty.lad" "${workdir}/empty.lad" 1
check empty_into_edge "${workdir}/empty.lad" "${workdir}/edge.lad" 1
check empty_into_edge_noninjective "${workdir}/empty.lad" "${workdir}/edge.lad" 1 --noninjective

# The worked example in dev_docs/split-counting.md.
check worked_example "${fixed}/worked_example_pattern.csv" "${fixed}/worked_example_target.csv" 1000

echo "${checked} instances checked, ${splits} of them split, ${nested} with nested splits, ${fails} failed"
echo "staged: ${staged_one} concluded in the first round, ${staged_two} went on to the second"
[ "${fails}" -eq 0 ]
