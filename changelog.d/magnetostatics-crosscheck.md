# Added

## English

- Tests: **galerkin's magnetostatic inductances are reported against the stored scikit-fem values of C1–C3.** `tests/galerkin/test_crosscheck_magnetostatics.py` solves each case once with `galerkin.magnetostatics.inductance_matrix` on a coarse structured mesh built from the record's inputs and emits the relative difference to the stored extrapolated matrix (0.3–0.7 %, the coarse mesh's discretization error). The comparison is report-only (different discretization). The pre-registered criterion 5 was judged from both tools' converged sequences, with a largest difference of 4.9e-6. The record structure is asserted: shapes, units, a symmetric stored matrix, and agreement of its energy and flux-linkage routes. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **galerkin 정자기 인덕턴스를 C1–C3의 scikit-fem 저장값과 나란히 보고합니다.** `tests/galerkin/test_crosscheck_magnetostatics.py`가 레코드의 입력으로 만든 거친 구조 메시에서 사례마다 `galerkin.magnetostatics.inductance_matrix`를 한 번 풀고, 저장된 외삽 행렬과의 상대 차이(0.3–0.7 %, 거친 메시의 이산화 오차)를 내보냅니다. 비교는 보고 전용입니다(다른 이산화). 사전 등록 기준 5는 두 도구의 수렴 계열로 판정했고 최대 차이는 4.9e-6입니다. 레코드 구조(모양, 단위, 저장 행렬의 대칭, 에너지와 쇄교 자속 두 경로의 일치)는 단언합니다. [저장 기준값](stored-reference-values.md).
