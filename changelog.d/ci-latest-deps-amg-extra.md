# Fixed

## English

- CI: **the latest-dependencies canary installs `galerkin[amg]`.** `latest-deps.yml` installed galerkin with `[test,figures,jax,torch,crosscheck]` but not the `amg` extra that the pinned environment provides (`pyamg==5.4.1` in `tools/requirements-py312-linux.txt`). Since the AMG preconditioner of the 3D elastic iteration landed (2026-12-14), every scheduled run from 2026-12-15 to 2026-12-18 failed on `tests/galerkin/test_elasticity3d_amg.py` and `test_elasticity3d_direct_fallback.py::test_d8_amg_without_fallback_iterates_with_amg_and_never_factors` with `No module named 'pyamg'`. The canary now installs `galerkin[test,figures,jax,torch,amg,crosscheck]`, so PyAMG resolves to the newest version its `pyproject.toml` bound allows. Tests, thresholds and the required checks are unchanged. [Development guide](docs/development.md#latest-dependencies-canary).

## 한국어

- CI: **최신 의존성 카나리가 `galerkin[amg]`를 설치합니다.** `latest-deps.yml`은 galerkin을 `[test,figures,jax,torch,crosscheck]`로 설치했고, 고정 환경이 제공하는 `amg` extra(`tools/requirements-py312-linux.txt`의 `pyamg==5.4.1`)는 빠져 있었습니다. 3D 탄성 반복의 AMG 전처리가 들어간 뒤(2026-12-14), 2026-12-15부터 2026-12-18까지 모든 예약 실행이 `tests/galerkin/test_elasticity3d_amg.py`와 `test_elasticity3d_direct_fallback.py::test_d8_amg_without_fallback_iterates_with_amg_and_never_factors`에서 `No module named 'pyamg'`로 실패했습니다. 이제 카나리는 `galerkin[test,figures,jax,torch,amg,crosscheck]`를 설치하므로, PyAMG는 `pyproject.toml` 범위가 허용하는 가장 새 버전으로 해석됩니다. 시험, 문턱, 필수 검사는 그대로입니다. [개발 안내](development.md#최신-의존성-카나리).
