#!/usr/bin/env bash
set -uo pipefail
lscpu | grep "Model name"
python -m pytest -q -s -p no:cacheprovider --durations=0 --durations-min=1 tests/galerkin/test_low_mach_buoyant_flow.py --junitxml=.validation/source-tests-1.xml
