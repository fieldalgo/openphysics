#!/usr/bin/env bash
# Run one part of the source suite in PROCESSES pytest processes at once. A part SHARD=k/n with p processes runs
# the parts p(k-1)+1 to pk of pn, each in its own process, so which test runs where is fixed before any starts, as
# with one process. The runner has four virtual CPUs and most tests use one.
# RESULTS is the start of the JUnit files' names; the least available memory goes beside them.
set -uo pipefail

part=${SHARD%/*} parts=${SHARD#*/}
total=$((parts * PROCESSES))
tier=()
if [ "$EVENT" = pull_request ]; then
  git -c core.quotePath=false diff --name-only HEAD^1 HEAD > "$RUNNER_TEMP/changed-files.txt" || exit 1
  # with "=": pytest reads a separate value as a test path and moves rootdir out of the checkout
  tier=(--fast "--changed-files=$RUNNER_TEMP/changed-files.txt")
fi

tests() {
  python -m pytest -q -ra -p openphysics_shard --shard "$1/$total" --together "$PROCESSES" "--cad-worker=$CAD_WORKER" "${tier[@]}" \
    --memory-record="${RESULTS}memory-of-$1.jsonl" --junitxml="$RESULTS$1.xml"
}

(
  least=
  while read -r _ now _ < <(grep MemAvailable /proc/meminfo); do
    if [ -z "$least" ] || [ "$now" -lt "$least" ]; then
      least=$now
      echo "$least kB" > "${RESULTS}memory-$part.txt"
    fi
    sleep 1
  done
) &
watch=$!

first=$(((part - 1) * PROCESSES + 1))
others=()
for ((shard = first + 1; shard < first + PROCESSES; shard++)); do
  tests "$shard" > "$RUNNER_TEMP/source-tests-$shard.log" 2>&1 &
  others+=("$shard:$!")
done
status=0
tests "$first" || status=$?
for other in "${others[@]}"; do
  wait "${other#*:}" || status=$?
  echo "==== part ${other%:*} of $total, in its own process beside part $first"
  cat "$RUNNER_TEMP/source-tests-${other%:*}.log"
done
kill "$watch" 2> /dev/null
echo "least memory available: $(cat "${RESULTS}memory-$part.txt")"
exit "$status"
