# Added

## English

- CI: **`Validate main-only`, a manual dispatch of only the jobs a pull request run does not run.** `.github/workflows/validate-main-only.yml` holds copies of meshloom's full V26 jobs, `geometry3d-full`, `studio-mesh3d-w8` and the dispatch-only `units-batch-equivalence`, with a gate job named `main-only`, at about a seventh of a full dispatch of `validate.yml` (about 820 runner-minutes). It counts as evidence for main-only steps only together with a green pull request run on the same head SHA. `validate.yml` is unchanged; `tools/tests/test_validate_main_only.py` checks that each copy equals its `validate.yml` job and that the copied set is exactly the push jobs a pull request run skips. A `workflow_dispatch` run's checks never satisfy or delay a pull request's required `tests`. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **pull request 실행이 돌리지 않는 job만 수동 실행하는 `Validate main-only`.** `.github/workflows/validate-main-only.yml`은 meshloom의 V26 전체 job, `geometry3d-full`, `studio-mesh3d-w8`, 수동 실행 전용 `units-batch-equivalence`의 복사본과 `main-only`라는 gate job을 담으며, `validate.yml` 전체 수동 실행(약 820 runner-분)의 약 7분의 1이 듭니다. 같은 head SHA의 green pull request 실행과 함께일 때에만 main 전용 단계의 증거가 됩니다. `validate.yml`은 바뀌지 않습니다. `tools/tests/test_validate_main_only.py`가 각 복사본이 `validate.yml`의 job과 같은지, 복사한 집합이 pull request 실행이 건너뛰는 push job과 정확히 같은지 확인합니다. `workflow_dispatch` 실행의 검사는 pull request의 필수 `tests`를 채우지도 늦추지도 않습니다. [개발 안내](development.md#ci가-돌리는-것).
