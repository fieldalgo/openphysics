#!/usr/bin/env bash
set -uo pipefail
lscpu | grep "Model name"
g=tests/galerkin
t() { python -m pytest -q -p no:cacheprovider --durations=0 --durations-min=1 "$@"; }
new=$PWD
case ${SHARD%/*} in
1) f=$(ls $g/test_laplace_corner_linear_field*.py)
   t $f --junitxml=.validation/source-tests-1.xml || exit 1
   cd old; old=$(ls -d $PWD/packages/*/src | paste -sd:)
   PYTHONPATH=$old python -c "import galerkin; print(galerkin.__file__)"
   PYTHONPATH=$old python -m pytest -q -p no:cacheprovider --durations=0 --durations-min=1 $f;;
2) t $g/test_crosscheck_harmonic_{guard,single_active,three_active}_circles.py $g/test_laplace_corner_harmonic_{,guard_,single_active_}field.py --junitxml=.validation/source-tests-2.xml;;
3) t tests/simcase/test_open_boundary_pml_independence.py --junitxml=.validation/source-tests-3.xml;;
4) PYTHONPATH=tests/simcase:tools/_probe python tools/_probe/order.py 0.5 && PYTHONPATH=tests/simcase:tools/_probe python tools/_probe/order.py 0.35;;
5|6) n=convergence; [ "${SHARD%/*}" = 6 ] && n=group_index
   python -m pytest -q -p no:cacheprovider -s -p openphysics_shard --memory-record=.validation/m.jsonl --durations=0 --durations-min=1 tests/simcase/test_open_boundary_$n.py; cat .validation/m.jsonl
   echo OLD; cd old; PYTHONPATH=$(ls -d $PWD/packages/*/src | grep -v meshloom | paste -sd:) python -m pytest -q -s -p no:cacheprovider --durations=0 --durations-min=1 tests/simcase/test_open_boundary_$n.py;;
esac
