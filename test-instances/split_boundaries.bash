#!/bin/bash
# The edges of --split-components and --split-statement that random instances do not reach:
#
#   - a pattern with no vertices has one solution, the empty one, and a statement says so;
#   - if there are no solutions, no statement is left, including one that was there before,
#     however early the solver finds out;
#   - a limit of 0 is refused;
#   - count_statement says so if it is given a graph that the statement is not about.
#
# split_proof_sweep.bash checks the proofs for patterns with no vertices.
#
# Usage:
#   split_boundaries.bash <solver> <count_statement> <workdir>

set -u

if [ "$#" -ne 3 ]; then
    echo "usage: $0 <solver> <count_statement> <workdir>" 1>&2
    exit 2
fi

solver="$1"
count_statement="$2"
workdir="$3"
mkdir -p "${workdir}" || exit 1

fails=0
fail() {
    echo "$@"
    fails=$((fails + 1))
}

printf '0\n' > "${workdir}/empty.lad"
printf '1\n0\n' > "${workdir}/vertex.lad"
printf '2\n1 1\n1 0\n' > "${workdir}/edge.lad"
printf '2\n0\n0\n' > "${workdir}/two.lad"
printf '3\n0\n0\n0\n' > "${workdir}/three.lad"
printf '3\n2 1 2\n2 0 2\n2 0 1\n' > "${workdir}/triangle.lad"
printf '6\n2 1 5\n2 0 2\n2 1 3\n2 2 4\n2 3 5\n2 0 4\n' > "${workdir}/hexagon.lad"
stmt="${workdir}/s.stmt"

# count <pattern> <target> [extra options...]: the solver's output, writing to ${stmt}
count() {
    local pattern="$1" target="$2"
    shift 2
    "${solver}" --count-solutions --split-components 1000 --split-statement "${stmt}" "$@" \
        --format lad "${workdir}/${pattern}.lad" "${workdir}/${target}.lad" 2>&1
}

for target in empty vertex edge; do
    for injectivity in "" --noninjective; do
        rm -f "${stmt}"
        count empty "${target}" ${injectivity} | grep -q '^solution_count = 1$' ||
            fail "empty pattern into ${target} ${injectivity}: not one solution"
        "${count_statement}" "${stmt}" | grep -q '^count = 1$' ||
            fail "empty pattern into ${target} ${injectivity}: the statement does not count one"
    done
done

# an earlier run's statement, then no solutions: known from the sizes alone, from the
# filtering before search, and only from search
for instance in "three edge" "edge two" "triangle hexagon --no-supplementals"; do
    count edge edge > /dev/null
    [ -s "${stmt}" ] || fail "no statement for an edge into an edge"
    # shellcheck disable=SC2086
    count ${instance} | grep -q '^solution_count = 0$' || fail "${instance}: has solutions"
    [ -e "${stmt}" ] && fail "${instance}: the previous statement is still there"
done

"${solver}" --count-solutions --split-components 0 --noninjective --format lad "${workdir}/two.lad" "${workdir}/three.lad" 2>&1 |
    grep -q 'needs a limit of at least 1' || fail "--split-components 0 was not refused"

count edge edge > /dev/null
for option in pattern target; do
    if "${count_statement}" --render --format lad "--${option}" "${workdir}/three.lad" "${stmt}" > "${workdir}/render.out" 2>&1; then
        fail "count_statement took a --${option} of the wrong size"
    fi
    grep -q "the ${option} does not have one vertex per" "${workdir}/render.out" ||
        fail "count_statement does not say that the --${option} is the wrong size"
done

[ "${fails}" -eq 0 ]
