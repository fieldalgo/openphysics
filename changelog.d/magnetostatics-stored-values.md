# Added

## English

- Tests: **stored scikit-fem values for the 2D magnetostatic inductance cases C1–C3.** Five records in `tests/galerkin/reference_values/scikit-fem/` hold an independent scikit-fem 12.0.2 solve (planar `A_z`, axisymmetric `A_phi`; P1 and P2 on its own structured meshes, five nested levels each) of a rectangular conductor in a box (C1), two conductors without and with a μr = 1000 plate (C2) and a ring without and with a μr = 1000 disc (C3). Each record keeps the series, the Richardson value and the difference of the last two levels; P1 and P2 Richardson values agree within 9.5e-7. They are different-discretization, report-only comparisons. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **2D 정자기 인덕턴스 사례 C1–C3의 scikit-fem 저장값.** `tests/galerkin/reference_values/scikit-fem/`의 레코드 다섯 개에 상자 안 직사각형 도체(C1), μr = 1000 판이 없는·있는 도체 두 개(C2), μr = 1000 원판이 없는·있는 고리(C3)를 독립 scikit-fem 12.0.2(평면 `A_z`, 축대칭 `A_phi`; 자체 구조 격자의 P1·P2, 각각 중첩 5단계)로 푼 값을 담았습니다. 레코드마다 수렴 계열, Richardson 값, 마지막 두 단계 차를 담으며 P1과 P2의 Richardson 값은 9.5e-7 안에서 일치합니다. 다른 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
