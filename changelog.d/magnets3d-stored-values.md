# Added

## English

- Tests: **stored scikit-fem value for the 3D permanent-magnet sphere.** A record in `tests/galerkin/reference_values/scikit-fem/` holds the volume-weighted mean B_z inside a uniformly magnetised sphere (a = 0.1 m, Br = 1.2 T) on the registered coarsest mesh, solved by an independent scikit-fem 12.0.2 assembly with lowest-order Nédélec edges, the magnet load ∫ν Br·curl v, dipole wall data, a tree–cotree gauge and a direct solve. It is a same-discretization, report-only comparison. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **3D 영구 자석 구의 scikit-fem 저장값.** `tests/galerkin/reference_values/scikit-fem/`의 레코드에 균일 자화 구(a = 0.1 m, Br = 1.2 T) 안 부피 가중 평균 B_z를, 등록한 가장 거친 메시에서 독립 scikit-fem 12.0.2 조립(최저차 Nédélec 변, 자석 하중 ∫ν Br·curl v, 쌍극자 벽 자료, 트리–코트리 게이지, 직접 풀이)으로 푼 값을 담았습니다. 같은 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
