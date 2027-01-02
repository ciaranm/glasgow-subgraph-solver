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
# Each instance is then done again with --split-table-limit, with limits so small that splits are
# often abandoned, and what they wrote to the statement and the proof has to be taken back.
# Each instance is also run staged, half of them with those limits too, and with a first round of
# either one backtrack or the default. That round does not split, and counts solutions against its
# budget, so it either concludes with the whole count, or takes back what it counted and wrote and
# hands over to a second round that splits as usual.
# Some of the same instances are then run again with an assumption, for which VeriPB says
# UNDER ASSERTIONS rather than VERIFIED, and with branching lists, and with both along with
# staging and those limits.
# Then seven fixed instances from test-instances/split, described below.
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
abandoned=0
shared=0

# check <tag> <pattern> <target> <bound> [extra options...]
# with the options for when to abandon a split in the array limits
limits=()
# and options only for the solve that is being checked, not the one it is compared with
ordering=()
ordered=0
check() {
    local tag="$1" pat="$2" tgt="$3" bound="$4"
    shift 4
    local stmt="${workdir}/${tag}.stmt"
    local proof="${workdir}/${tag}"
    rm -f "${stmt}" "${proof}.opb" "${proof}.pbp" "${proof}.tagged.opb"
    checked=$((checked + 1))

    local want got out counted verified format=lad verdict=VERIFIED
    [[ " $* " == *" --assume "* ]] && verdict="UNDER ASSERTIONS"
    [[ "${pat}" == *.csv ]] && format=csv
    want=$("${solver}" --format "${format}" --count-solutions "$@" "${pat}" "${tgt}" | grep '^solution_count')
    out=$("${solver}" --format "${format}" --count-solutions --no-clique-detection "$@" --split-components "${bound}" ${limits[@]+"${limits[@]}"} ${ordering[@]+"${ordering[@]}"} --split-statement "${stmt}" \
        --prove "${proof}" "${pat}" "${tgt}" 2>&1)
    got=$(echo "${out}" | grep '^solution_count')
    if [ -z "${want}" ] || [ "${want}" != "${got}" ]; then
        echo "${tag}: counts differ: '${want}' and '${got}'"
        fails=$((fails + 1))
        return
    fi
    echo "${out}" | grep -q '^splits = [1-9]' && splits=$((splits + 1))
    echo "${out}" | grep -q '^nested_splits = [1-9]' && nested=$((nested + 1))
    echo "${out}" | grep -q '^pattern_orbits_ordered = [1-9]' && ordered=$((ordered + 1))
    echo "${out}" | grep -q '^staged_rounds = 1' && staged_one=$((staged_one + 1))
    echo "${out}" | grep -q '^staged_rounds = 2' && staged_two=$((staged_two + 1))
    echo "${out}" | grep -q '^split_abandoned = [1-9]' && abandoned=$((abandoned + 1))
    echo "${out}" | grep -q '^statement_nodes_shared = [1-9]' && shared=$((shared + 1))

    if [ -s "${stmt}" ]; then
        counted=$("${count_statement}" "${stmt}" --opb "${proof}.tagged.opb" | grep '^count' | sed 's/count/solution_count/')
        if [ "${counted}" != "${want}" ]; then
            echo "${tag}: count_statement says '${counted}', not '${want}'"
            fails=$((fails + 1))
            return
        fi
        verified=$("${veripb}" --force-checked-deletion "${proof}.opb" "${proof}.pbp" "${proof}.tagged.opb" 2>&1 | grep '^s ')
        if ! echo "${verified}" | grep -q "^s ${verdict} OUTPUT EQUIENUMERABLE"; then
            echo "${tag}: the proof does not verify as equienumerable with the tagged formula"
            fails=$((fails + 1))
        fi
    else
        verified=$("${veripb}" --force-checked-deletion "${proof}.opb" "${proof}.pbp" 2>&1 | grep '^s ')
        if ! echo "${verified}" | grep -q "^s ${verdict} COMPLETE ENUMERATION OF 0 SOLUTIONS"; then
            echo "${tag}: no statement, but the proof does not conclude that there are no solutions"
            fails=$((fails + 1))
        fi
    fi
}

bounds=(1 4 64 1000000)
table_limits=(0 1 3 8 30)
pair_limits=(10 1000000)
wastes=(0 100 100000)
for seed in $(seq 1 150); do
    tag="sps_${seed}"
    pat="${workdir}/${tag}_pattern.lad"
    tgt="${workdir}/${tag}_target.lad"
    awk -v seed="${seed}" -v which=pattern "${generate}" > "${pat}"
    awk -v seed="${seed}" -v which=target "${generate}" > "${tgt}"
    injectivity=()
    [ $((seed % 3)) -eq 1 ] && injectivity=(--noninjective)
    limits=()
    check "${tag}" "${pat}" "${tgt}" "${bounds[$((seed % 4))]}" ${injectivity[@]+"${injectivity[@]}"}
    limits=(--split-table-limit "${table_limits[$((seed % 5))]}" --split-pair-limit "${pair_limits[$((seed % 7 % 2))]}"
        --split-waste-percent "${wastes[$((seed % 11 % 3))]}")
    check "${tag}_limits" "${pat}" "${tgt}" "${bounds[$((seed % 13 % 2))]}" ${injectivity[@]+"${injectivity[@]}"}
    # staged: seeds that are 0 or 2 modulo 4 without limits, and 1 or 3 with them
    [ $((seed % 2)) -eq 0 ] && limits=()
    first_round=()
    [ $((seed % 4)) -le 1 ] && first_round=(--staged-first-round-backtracks 1)
    check "${tag}_staged" "${pat}" "${tgt}" "${bounds[$((seed % 4))]}" ${injectivity[@]+"${injectivity[@]}"} --staged ${first_round[@]+"${first_round[@]}"}
done
limits=()

# The injective ones again with the pattern's symmetries, with and without limits, and some staged.
ordering=(--pattern-symmetries order)
for seed in $(seq 1 150); do
    [ $((seed % 3)) -eq 1 ] && continue
    tag="sps_${seed}"
    staged=()
    limits=()
    [ $((seed % 2)) -eq 0 ] && limits=(--split-table-limit "${table_limits[$((seed % 5))]}" --split-pair-limit "${pair_limits[$((seed % 7 % 2))]}"
        --split-waste-percent "${wastes[$((seed % 11 % 3))]}")
    [ $((seed % 5)) -eq 0 ] && staged=(--staged --staged-first-round-backtracks 1)
    check "${tag}_order" "${workdir}/${tag}_pattern.lad" "${workdir}/${tag}_target.lad" "${bounds[$((seed % 4))]}" ${staged[@]+"${staged[@]}"}
done
limits=()

# Patterns with more symmetry: a four-cycle, a star, two disjoint edges and a vertex on its own,
# and a directed three-cycle, whose automorphisms only rotate it.
printf '4\n2 1 3\n2 0 2\n2 1 3\n2 0 2\n' > "${workdir}/c4.lad"
printf '5\n4 1 2 3 4\n1 0\n1 0\n1 0\n1 0\n' > "${workdir}/star.lad"
printf '5\n1 1\n1 0\n1 3\n1 2\n0\n' > "${workdir}/edges.lad"
printf '7\n5 1 2 3 4 5\n5 0 2 3 4 6\n4 0 1 5 6\n4 0 1 4 6\n4 0 1 3 5\n3 0 2 4\n3 1 2 3\n' > "${workdir}/seven.lad"
for name in c4 star edges; do
    check "order_${name}" "${workdir}/${name}.lad" "${workdir}/seven.lad" 1000000
done
printf 'a>b\nb>c\nc>a\n' > "${workdir}/c3.csv"
printf 'a>b\nb>c\nc>a\nb>a\nc>d\nd>a\na>e\ne>b\ne>c\n' > "${workdir}/five.csv"
check order_directed "${workdir}/c3.csv" "${workdir}/five.csv" 1000000

# The sizes of the orbits matter: make the smaller one of the four-cycle's, which has two members, have
# three, with everything in the statement to match, and the proof is no longer for that statement.
count=$(grep '^count' <<< "$("${count_statement}" "${workdir}/order_c4.stmt")" | sed 's/count = //')
sed -e '/^(domain /s/ 2)$/ 3)/' -e 's/ 2 distinct (5) (0 1))$/ 3 distinct (5) (0 1 2))/' -e "s/^(\([0-9]*\) ${count} and /(\1 $((count / 2 * 3)) and /" \
    "${workdir}/order_c4.stmt" > "${workdir}/order_wrong.stmt"
checked=$((checked + 1))
if ! "${count_statement}" "${workdir}/order_wrong.stmt" --opb "${workdir}/order_wrong.opb" | grep -q "^count = $((count / 2 * 3))$"; then
    echo "order_wrong: the statement with the wrong count is not a valid one, so this tests nothing"
    fails=$((fails + 1))
elif "${veripb}" --force-checked-deletion "${workdir}/order_c4.opb" "${workdir}/order_c4.pbp" "${workdir}/order_wrong.opb" 2>&1 | grep -q '^s VERIFIED OUTPUT'; then
    echo "order_wrong: a statement with the wrong count verifies"
    fails=$((fails + 1))
fi
ordering=()

# An assumption, which some instances have no solutions under, and lists which change where
# the search goes, so which splits it finds, both outside and inside components.
for seed in $(seq 1 60); do
    tag="sps_${seed}"
    options=(); [ $((seed % 3)) -eq 1 ] && options=(--noninjective)
    assume=(--assume "$((seed % 4))=$((seed % 5))")
    lists=(--branch-first-on 3,1 --branch-assigning-first 4,2)
    for arm in assume lists both everything; do
        case "${arm}" in
            assume) extra=("${assume[@]}") ;;
            lists) extra=("${lists[@]}") ;;
            both) extra=("${assume[@]}" "${lists[@]}") ;;
            everything)
                extra=("${assume[@]}" "${lists[@]}" --staged --staged-first-round-backtracks 1)
                limits=(--split-table-limit "${table_limits[$((seed % 5))]}" --split-pair-limit "${pair_limits[$((seed % 7 % 2))]}"
                    --split-waste-percent "${wastes[$((seed % 11 % 3))]}")
                ;;
        esac
        check "${tag}_${arm}" "${workdir}/${tag}_pattern.lad" "${workdir}/${tag}_target.lad" \
            "${bounds[$((seed % 4))]}" ${options[@]+"${options[@]}"} "${extra[@]}"
        limits=()
    done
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

# Three fixed instances, from a random search, for what is left behind by an abandoned split. In
# the first, a later split would use a result cached inside the abandoned one, whose nodes
# have gone. In the second, the abandoned split is at the root, where the search starts out at
# proof level 0, so its lines would not be wiped with the rest. In the third, a node written after
# the abandoned split has the number of one inside it, and needs its own footprint lemma.
limits=(--split-table-limit 4 --split-pair-limit 3 --split-waste-percent 100)
check abandoned_cached_result "${fixed}/abandoned_cached_result_pattern.lad" "${fixed}/abandoned_cached_result_target.lad" 16
limits=(--split-table-limit 2 --split-pair-limit 30 --split-waste-percent 100 --split-cache-limit 1)
check abandoned_at_root "${fixed}/abandoned_at_root_pattern.lad" "${fixed}/abandoned_at_root_target.lad" 4
limits=(--split-table-limit 50 --split-pair-limit 30 --split-waste-percent 100)
check abandoned_footprint "${fixed}/abandoned_footprint_pattern.lad" "${fixed}/abandoned_footprint_target.lad" 1

echo "${checked} instances checked, ${splits} of them split, ${nested} with nested splits, ${abandoned} with abandoned splits, ${shared} with shared nodes, ${ordered} with symmetries ordered, ${fails} failed"
echo "staged: ${staged_one} concluded in the first round, ${staged_two} went on to the second"
[ "${fails}" -eq 0 ] && [ "${abandoned}" -ge 30 ] && [ "${shared}" -ge 30 ] && [ "${ordered}" -ge 50 ]
