# Added

## English

- Tests: **stored scikit-fem value for the magnet-above-iron force case I1.** A record in `tests/galerkin/reference_values/scikit-fem/` holds an independent scikit-fem 12.0.2 solve of a 4 × 2 mm permanent magnet (Br = 1.2 T, μrec = 1.05) 0.5 mm above an 8 × 2 mm block with μr = 1000: the force per depth on the magnet by moved-mesh virtual work, P1 and P2 on its own structured meshes, five nested levels each, with closed-contour Maxwell line integrals as an independent check. It is a different-discretization, report-only comparison. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **철 블록 위 자석 힘 사례 I1의 scikit-fem 저장값.** `tests/galerkin/reference_values/scikit-fem/`의 레코드에 μr = 1000인 8 × 2 mm 블록 위 0.5 mm에 놓인 4 × 2 mm 영구 자석(Br = 1.2 T, μrec = 1.05)을 독립 scikit-fem 12.0.2로 푼 값을 담았습니다. 자석이 받는 깊이당 힘을 격자 이동 가상일로 구했고(자체 구조 격자의 P1·P2, 각각 중첩 5단계), 닫힌 경로 Maxwell 응력 선적분으로 독립 점검했습니다. 다른 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
