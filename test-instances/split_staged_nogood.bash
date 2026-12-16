#!/bin/bash
# Staged splitting must not carry the first round's nogoods into the second round. On this
# instance, with them let in (might_have_watches true under --split-components), a nogood
# that cites a decision above a split prunes a component's table, the pruned table is used
# again from the cache where that decision was different, and the count comes out as 14886
# rather than 14890, for every first round of 2 to 40 backtracks. See "Staging" in
# dev_docs/split-counting.md. The value ordering is fixed, because the default one is random
# and platform-dependent, and the miscount depends on the search order.
#
# Usage:
#   split_staged_nogood.bash <solver>

set -u

if [ "$#" -ne 1 ]; then
    echo "usage: $0 <solver>" 1>&2
    exit 2
fi

solver="$1"
dir="$(dirname "$0")/split"

for staged in "" "--staged --staged-first-round-backtracks 15"; do
    # shellcheck disable=SC2086
    out=$("${solver}" --count-solutions --value-ordering degree --restarts none --split-components 1000000 ${staged} \
        --format lad "${dir}/staged_nogood_pattern.lad" "${dir}/staged_nogood_target.lad") || exit 1
    if ! echo "${out}" | grep -q '^solution_count = 14890$'; then
        echo "expected 14890 solutions with '${staged}':"
        echo "${out}"
        exit 1
    fi
done

# the staged run has to reach the second round for this to test anything
if ! echo "${out}" | grep -q '^staged_rounds = 2$'; then
    echo "expected the staged run to go on to its second round:"
    echo "${out}"
    exit 1
fi
