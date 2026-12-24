#!/usr/bin/env bash
set -uo pipefail
lscpu | grep "Model name"
A=$RUNNER_TEMP/args; mkdir -p "$A"
python tools/_probe/slowplan.py "${SHARD%/*}" "${SHARD#*/}" "$A"
t() { # lane
  [ -s "$A/args-$1.txt" ] || return 0
  for try in 1 2 3; do
    python -m pytest --collect-only -q -p no:cacheprovider "@$A/args-$1.txt" > "$A/c-$1.txt" 2>&1 && break
    grep -oE "not found: .*" "$A/c-$1.txt" | sed "s#not found: $PWD/##" | sort -u > "$A/gone-$1.txt"
    echo "gone:"; cat "$A/gone-$1.txt"
    grep -vxFf "$A/gone-$1.txt" "$A/args-$1.txt" > "$A/n" && mv "$A/n" "$A/args-$1.txt"
  done
  python -m pytest -q -p no:cacheprovider "@$A/args-$1.txt" --junitxml=".validation/source-tests-$((3 * (${SHARD%/*} - 1) + $1 + 1)).xml"
}
t 0
t 1 > "$A/l1" 2>&1 & a=$!
t 2; s=$?
wait $a || s=1
cat "$A/l1"
exit $s
