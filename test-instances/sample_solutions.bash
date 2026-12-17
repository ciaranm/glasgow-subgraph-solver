#!/bin/bash
# --sample-solutions and the seeds, from the command line:
#
#   - a sample is of different solutions that --print-all-solutions also finds, and of all of
#     them if it asks for that many, with and without --split-components;
#   - the solver gives the same sample from a counting statement whether or not the statement
#     goes to a file, and so does count_statement from the file;
#   - the same --sample-seed gives the same sample, and not giving one gives different ones;
#   - not giving a --heuristic-seed gives the same search every time, and giving one can
#     change it;
#   - nothing about the sample gets into a proof;
#   - there is no sample if there are no solutions, and it is refused where it cannot be had.
#
# Usage:
#   sample_solutions.bash <solver> <count_statement> <workdir>

set -u

if [ "$#" -ne 3 ]; then
    echo "usage: $0 <solver> <count_statement> <workdir>" 1>&2
    exit 2
fi

solver="$1"
count_statement="$2"
workdir="$3"
mkdir -p "${workdir}" || exit 1
dir="$(dirname "$0")/split"
pattern="${dir}/worked_example_pattern.csv"
target="${dir}/worked_example_target.csv"
stmt="${workdir}/s.stmt"

fails=0
fail() {
    echo "$@"
    fails=$((fails + 1))
}

solve() {
    "${solver}" --format csv "$@" "${pattern}" "${target}"
}

# only the sample, as the solutions themselves
sample() {
    grep '^sample = ' | sed 's/^sample = //'
}

solve --print-all-solutions | grep '^mapping = ' | sed 's/^mapping = //' | sort > "${workdir}/all"
[ "$(wc -l < "${workdir}/all")" -eq 56 ] || fail "expected 56 solutions"

for split in "" "--split-components 1000" "--split-components 1 --split-table-limit 2"; do
    for n in 0 1 10 55 56 57 1000000000000; do
        want=$((n < 56 ? n : 56))
        # shellcheck disable=SC2086
        solve --sample-solutions "${n}" ${split} | sample | sort > "${workdir}/sample"
        [ "$(sort -u "${workdir}/sample" | wc -l)" -eq "${want}" ] && [ "$(wc -l < "${workdir}/sample")" -eq "${want}" ] ||
            fail "a sample of ${n} with '${split}' does not have ${want} different solutions"
        [ -z "$(comm -23 "${workdir}/sample" "${workdir}/all")" ] || fail "a sample of ${n} with '${split}' has something else in it"
    done

    # shellcheck disable=SC2086
    a=$(solve --sample-solutions 10 --sample-seed 1 ${split} | sample)
    # shellcheck disable=SC2086
    b=$(solve --sample-solutions 10 --sample-seed 1 ${split} | sample)
    # shellcheck disable=SC2086
    c=$(solve --sample-solutions 10 --sample-seed 2 ${split} | sample)
    [ "${a}" = "${b}" ] || fail "the same seed gives different samples with '${split}'"
    [ "${a}" != "${c}" ] || fail "different seeds give the same sample with '${split}'"
    # shellcheck disable=SC2086
    a=$(solve --sample-solutions 10 ${split} | sample)
    # shellcheck disable=SC2086
    b=$(solve --sample-solutions 10 ${split} | sample)
    [ "${a}" != "${b}" ] || fail "no seed gives the same sample twice with '${split}'"
done

# the seed that is printed is the one to give to get the same again
solve --sample-solutions 10 > "${workdir}/first"
seed=$(sed -n 's/^sample_seed = //p' "${workdir}/first")
[ "$(sample < "${workdir}/first")" = "$(solve --sample-solutions 10 --sample-seed "${seed}" | sample)" ] ||
    fail "the seed that was printed does not give the same sample"

# in memory, with a file, and from the file
a=$(solve --sample-solutions 10 --sample-seed 3 --split-components 1000 | sample)
b=$(solve --sample-solutions 10 --sample-seed 3 --split-components 1000 --split-statement "${stmt}" | sample)
c=$("${count_statement}" "${stmt}" --sample-solutions 10 --sample-seed 3 --format csv --pattern "${pattern}" --target "${target}" | sample)
[ "${a}" = "${b}" ] || fail "writing the statement to a file changes the sample"
[ "${a}" = "${c}" ] || fail "count_statement gives a different sample"
[ "$("${count_statement}" "${stmt}" --sample-solutions 100 | sample | sort -u | wc -l)" -eq 56 ] || fail "count_statement does not give all 56 solutions"

# the order that solutions are found in shows the search tree
order() {
    solve --print-all-solutions "$@" | grep '^mapping = ' | cksum
}
[ "$(order)" = "$(order)" ] || fail "no heuristic seed gives different searches"
[ "$(order --heuristic-seed 1)" = "$(order --heuristic-seed 1)" ] || fail "the same heuristic seed gives different searches"
[ "$(order --heuristic-seed 1)" != "$(order --heuristic-seed 2)" ] || fail "different heuristic seeds give the same search"

# the proof is the same with and without a sample
for options in "" "--no-clique-detection --split-components 1000 --split-statement ${stmt}"; do
    # shellcheck disable=SC2086
    solve --count-solutions ${options} --prove "${workdir}/without" > /dev/null || fail "no proof without a sample"
    cp "${stmt}" "${stmt}.without"
    # shellcheck disable=SC2086
    solve --sample-solutions 5 ${options} --prove "${workdir}/with" | grep -c '^sample = ' | grep -q '^5$' || fail "no sample of 5 with a proof"
    for suffix in opb pbp; do
        cmp "${workdir}/without.${suffix}" "${workdir}/with.${suffix}" || fail "the ${suffix} file changes with a sample"
    done
    cmp "${stmt}" "${stmt}.without" || fail "the statement changes with a sample"
done

# no solutions: a triangle into an edge, a triangle into a path, and refused only by searching
printf '3\n2 1 2\n2 0 2\n2 0 1\n' > "${workdir}/triangle.lad"
printf '2\n1 1\n1 0\n' > "${workdir}/edge.lad"
printf '6\n2 1 5\n2 0 2\n2 1 3\n2 2 4\n2 3 5\n2 0 4\n' > "${workdir}/hexagon.lad"
for tgt in edge hexagon; do
    for split in "" "--split-components 1000"; do
        # shellcheck disable=SC2086
        out=$("${solver}" --sample-solutions 3 ${split} --format lad "${workdir}/triangle.lad" "${workdir}/${tgt}.lad") || fail "no solutions is an error"
        echo "${out}" | grep -q '^solution_count = 0$' || fail "expected no solutions"
        echo "${out}" | grep -q '^sample = ' && fail "a sample of no solutions"
    done
done

refused() {
    local message="$1"
    shift
    out=$(solve "$@" 2>&1) && fail "not refused: $*"
    echo "${out}" | grep -q -e "${message}" || fail "refused, but not because '${message}': $*"
}
refused "cannot be used with --solution-limit" --sample-solutions 3 --solution-limit 5
refused "needs --sample-solutions" --sample-seed 3
refused "cannot be used with decomposition" --sample-solutions 3 --decomposition
"${count_statement}" "${stmt}" --sample-seed 3 > /dev/null 2>&1 && fail "count_statement takes a seed without a sample"

[ "${fails}" -eq 0 ]
