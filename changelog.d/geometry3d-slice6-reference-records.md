# Added

## English

- tests: **stored references for two 3D cases of the geometry engine (stage 5, slice 6).** Each has its own Gmsh mesh and a scikit-fem solve, extrapolated by Richardson with an error estimate. On the box via under a heat spreader, our heat rate Q and the via's mean temperature rise Tm converge to the reference: Q at order 1.36, 8.4e-4 at h = 0.05 m; Tm at order 1.69, 8.3e-4. The largest rise ΔT_max is within 1e-2 at every level, but its registered monotonicity and order gates failed, so it is kept as a regression guard. The block-loaded cavity C9 cannot gate: the finest levels need more memory than the 16 GB machine had. [3D boxes and slab layers](docs/packages/simcase/geometry_engine3d.md#stored-references-slice-6).

## 한국어

- tests: **기하 엔진의 3D 경우 둘에 저장 참조를 둡니다(5단계, 슬라이스 6).** 각각 자체 Gmsh 메시와 scikit-fem 풀이를 쓰고, 오차 추정과 함께 Richardson으로 외삽합니다. 열 확산판 아래 상자 비아에서 우리 열전달률 Q와 비아의 평균 온도 상승 Tm은 참조로 수렴합니다: Q는 차수 1.36, h = 0.05 m에서 8.4e-4이고 Tm은 차수 1.69, 8.3e-4입니다. 가장 큰 상승 ΔT_max는 모든 수준에서 1e-2 안이지만 등록한 단조성과 차수 기준을 통과하지 못해 회귀 감시로 둡니다. 블록을 넣은 공동 C9는 기준이 될 수 없습니다: 가장 고운 수준에는 16 GB 기계보다 많은 메모리가 필요합니다. [3D 상자와 판 층](packages/simcase/geometry_engine3d.md#저장된-참조슬라이스-6).
