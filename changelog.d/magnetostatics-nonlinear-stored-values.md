# Added

## English

- Tests: **stored scikit-fem values for the nonlinear magnetostatic plate case.** A record in `tests/galerkin/reference_values/scikit-fem/` holds an independent scikit-fem 12.0.2 solve of two 5500 A conductors above an 8 × 1 mm plate with a Fröhlich B-H curve (μi = 1000, Bs = 1.6 T): its own Newton on the energy functional, P1 and P2 on its own structured meshes, five nested levels each. It keeps the secant (single excitation and operating point) and incremental 2 × 2 inductance matrices per length, their Richardson values and the difference of the last two levels; P1 and P2 Richardson values agree within 1.4e-7. It is a different-discretization, report-only comparison. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **비선형 정자기 판 사례의 scikit-fem 저장값.** `tests/galerkin/reference_values/scikit-fem/`의 레코드에 5500 A 도체 두 개 아래 Fröhlich B-H 곡선(μi = 1000, Bs = 1.6 T)을 가진 8 × 1 mm 판을 독립 scikit-fem 12.0.2(에너지 범함수의 자체 Newton, 자체 구조 격자의 P1·P2, 각각 중첩 5단계)로 푼 값을 담았습니다. 깊이당 할선(단독 여기, 작동점)·증분 2 × 2 인덕턴스 행렬과 Richardson 값, 마지막 두 단계 차를 담으며 P1과 P2의 Richardson 값은 1.4e-7 안에서 일치합니다. 다른 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
