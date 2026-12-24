#!/usr/bin/env bash
# Run a command of an earlier step beside the next steps:
#   background.sh start NAME COMMAND...   returns at once
#   background.sh wait NAME               prints what it printed and ends as it ended
# A command that was never started, or that takes more than BACKGROUND_LIMIT seconds (300) to end, is an error.
set -uo pipefail
action=${1:?start or wait} folder=${RUNNER_TEMP:?}/background/${2:?name}
case $action in
start)
  shift 2
  mkdir -p "$(dirname "$folder")" && mkdir "$folder" || exit 1
  # in a session of its own, away from the step's output: the step would wait for either to close
  FOLDER=$folder setsid bash -c '"$@" > "$FOLDER/log" 2>&1; echo $? > "$FOLDER/part"; mv "$FOLDER/part" "$FOLDER/status"' \
    - "$@" < /dev/null > /dev/null 2>&1 &
  ;;
wait)
  [ -d "$folder" ] || { echo "::error::$2 was not started"; exit 1; }
  for ((k = 0; k < 10 * ${BACKGROUND_LIMIT:-300}; k++)); do
    [ -e "$folder/status" ] && break
    sleep 0.1
  done
  cat "$folder/log"
  [ -e "$folder/status" ] || { echo "::error::$2 did not end"; exit 1; }
  status=$(cat "$folder/status")
  [ "$status" = 0 ] || echo "::error::$2 ended with status $status"
  exit "$status"
  ;;
*) echo "::error::start or wait, not $action"; exit 2 ;;
esac
