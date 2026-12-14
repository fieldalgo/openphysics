# Fixed

## English

- Tests: **five test modules no longer import the Unix-only `resource` module at module level.** `test_acoustics3d_pml_monopole.py`, `test_elasticity3d_refsol_convergence.py`, `test_elasticity3d_refsol_mixed.py`, `test_elasticity3d_refsol_mixed_retry.py` and `test_studio_stress3d_caps.py` import it inside the functions that measure memory or set a memory limit, so the modules can be collected where `resource` does not exist (Windows). No assertion changes. Running these tests on Windows has not been verified.

## 한국어

- 시험: **시험 모듈 다섯 개가 Unix 전용 `resource` 모듈을 모듈 최상위에서 가져오지 않습니다.** `test_acoustics3d_pml_monopole.py`, `test_elasticity3d_refsol_convergence.py`, `test_elasticity3d_refsol_mixed.py`, `test_elasticity3d_refsol_mixed_retry.py`, `test_studio_stress3d_caps.py`는 메모리를 재거나 메모리 한도를 거는 함수 안에서 가져오므로, `resource`가 없는 곳(Windows)에서도 모듈을 수집할 수 있습니다. 단언은 바뀌지 않았습니다. Windows에서 이 시험을 실행한 검증은 없습니다.
