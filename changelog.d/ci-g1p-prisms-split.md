# Changed

## English

- CI: **G1-P in full runs as two main-only jobs, split by seed.** `geometry3d-full-g1p-prisms` reached 18:08 on a main push (run 46667367153), close to the 20-minute rule for a family. `geometry3d-full-g1p-prisms-1` runs the 100 odd prism-set seeds and the rest of `tests/simcase/test_geometry_engine3d_extrude.py`, and `geometry3d-full-g1p-prisms-2` the 100 even seeds, chosen by `OPENPHYSICS_GEOMETRY3D_G1P_PART=k/n` (seed % n == k % n, read only with `OPENPHYSICS_GEOMETRY3D_FULL=1`). Each part's JUnit check names its exact seeds, and `tools/tests/test_main_only_split.py` checks that the two sets are disjoint and together all 200. Local and pull-request runs are unchanged. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **G1-P 전체가 시드별로 나뉜 main 전용 job 두 개로 돕니다.** `geometry3d-full-g1p-prisms`가 main push에서 18:08까지 걸려(run 46667367153) 묶음의 20분 규칙에 가까웠습니다. `geometry3d-full-g1p-prisms-1`은 프리즘 집합의 홀수 시드 100개와 `tests/simcase/test_geometry_engine3d_extrude.py`의 나머지를, `geometry3d-full-g1p-prisms-2`는 짝수 시드 100개를 돌리며, `OPENPHYSICS_GEOMETRY3D_G1P_PART=k/n`(seed % n == k % n, `OPENPHYSICS_GEOMETRY3D_FULL=1`일 때에만 읽음)으로 고릅니다. 각 부분의 JUnit 검사는 자기 시드를 정확히 적고, `tools/tests/test_main_only_split.py`는 두 집합이 겹치지 않고 합쳐 200개 모두인지 확인합니다. 로컬 실행과 pull request 실행은 그대로입니다. [개발 안내](development.md#ci가-돌리는-것).
