# Added

## English

- Tests: **the 2D crack-tip integrals against stored scikit-fem values, in the suite.** `tests/galerkin/test_crosscheck_skfem_fracture2d.py` compares J, K_I and K_II for a crack in a disc under the Williams mode I and mixed-mode boundary displacement (plane strain) and for a centre-cracked plate in tension (plane stress) with an independent scikit-fem 12.0.2 P1 solve on the same meshes, threshold 1e-10; it agrees to 2.4e-13. The meshes are built with meshine `candidate_order="canonical"` and checked by SHA-256, so they no longer depend on the CPU's SIMD level; the stored values were regenerated on them (a rebaseline from the earlier, CPU-dependent meshes; threshold unchanged). [2D crack-tip integrals](docs/packages/galerkin/fracture2d.md).

## 한국어

- 시험: **2D 균열 끝 적분을 저장된 scikit-fem 값과 시험 모음에서 비교.** `tests/galerkin/test_crosscheck_skfem_fracture2d.py`가 Williams 모드 I·혼합 모드 경계 변위를 받는 원판 균열(평면 변형률)과 인장을 받는 중앙 균열 판(평면 응력)의 J, K_I, K_II를 같은 메시에서 푼 독립 scikit-fem 12.0.2 P1 결과와 기준 1e-10으로 비교하며, 2.4e-13까지 일치합니다. 메시는 meshine `candidate_order="canonical"`로 만들고 SHA-256으로 확인하므로 더는 CPU의 SIMD 수준에 따라 달라지지 않습니다. 저장값은 이 메시에서 다시 생성했습니다(이전의 CPU 의존 메시에서 바꾼 재기준화, 기준은 그대로). [2D 균열 끝 적분](packages/galerkin/fracture2d.md).
