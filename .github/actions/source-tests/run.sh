#!/usr/bin/env bash
# Run one part SHARD=k/n of the source suite in PROCESSES pytest processes. With two or more, the runner's tests are
# divided into one share more than there are processes: first the tests that need the memory to themselves
# (tools/shards/memory_files.json), alone, and then the other shares at the same time. Which test is in which share is
# fixed before any starts, so every test runs once. The runner has four virtual CPUs and most tests use one.
# RESULTS is the start of the names of the JUnit files, the logs and the memory records.
set -uo pipefail

part=${SHARD%/*} parts=${SHARD#*/}
width=$((PROCESSES > 1 ? PROCESSES + 1 : 1))
total=$((parts * width))
tier=()
if [ "$EVENT" = pull_request ]; then
  git -c core.quotePath=false diff --name-only HEAD^1 HEAD > "$RUNNER_TEMP/changed-files.txt" || exit 1
  # with "=": pytest reads a separate value as a test path and moves rootdir out of the checkout
  tier=(--fast "--changed-files=$RUNNER_TEMP/changed-files.txt")
fi

tests() {
  python -m pytest -q -ra -p openphysics_shard --shard "$1/$total" --processes "$PROCESSES" "--cad-worker=$CAD_WORKER" \
    "${tier[@]}" "--memory-record=${RESULTS}memory-of-$1.jsonl" --junitxml="$RESULTS$1.xml"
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

first=$(((part - 1) * width + 1))
status=0
if [ "$PROCESSES" -gt 1 ]; then
  echo "==== share $first of $total, alone"
  tests "$first" || status=$?
  first=$((first + 1))
fi
others=()
for ((shard = first + 1; shard < first + PROCESSES; shard++)); do
  # beside the results, so that the artifact has it when the job is cancelled or times out
  tests "$shard" > "$RESULTS$shard.log" 2>&1 &
  others+=("$shard:$!")
done
echo "==== share $first of $total"
tests "$first" || status=$?
for other in "${others[@]}"; do
  wait "${other#*:}" || status=$?
  echo "==== share ${other%:*} of $total, at the same time as share $first"
  cat "$RESULTS${other%:*}.log"
done
kill "$watch" 2> /dev/null
echo "least memory available: $(cat "${RESULTS}memory-$part.txt")"
exit "$status"
