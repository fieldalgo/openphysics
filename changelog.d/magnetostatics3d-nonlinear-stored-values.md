# Added

## English

- Tests: **stored scikit-fem value for the 3D nonlinear toroid core.** A record in `tests/galerkin/reference_values/scikit-fem/` holds the flux linkage of the toroid source around a Fröhlich core (μi = 1000, Bs = 1.6 T) on the registered coarsest mesh, solved by an independent scikit-fem 12.0.2 assembly with lowest-order Nédélec edges, a tree–cotree gauge and its own Newton. It is a same-discretization, report-only comparison. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **3D 비선형 토로이드 철심의 scikit-fem 저장값.** `tests/galerkin/reference_values/scikit-fem/`의 레코드에 Fröhlich 철심(μi = 1000, Bs = 1.6 T)을 감싼 토로이드 원천의 쇄교 자속을, 등록한 가장 거친 메시에서 독립 scikit-fem 12.0.2 조립(최저차 Nédélec 변, 트리–코트리 게이지, 자체 Newton)으로 푼 값을 담았습니다. 같은 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
