# Fixed

## English

- `galerkin`, `simcase`: **2D electrostatics no longer refuses large permittivity ratios for lost digits.** A valid plate capacitor was refused from a ratio of `1e3` with quadratic elements and `1e5` with linear ones, because conductor charges came from `K V`, whose rounding grows with the permittivity. They now come from potential differences, with one correction by the same factor, in the plane and axisymmetric, on NumPy, JAX and PyTorch. Results change at rounding level. The free residual is measured against the flux itself, which is stricter, and a held node that lost its potential is refused. The correction costs time in small problems: one linear `capacitance_matrix` at 14,641 nodes takes 0.15 s of CPU instead of 0.10 s, a quadratic one on 60 × 60 cells 0.74 s instead of 0.61 s ([details](docs/packages/galerkin/electrostatics.md)).
- `galerkin`, `sipi`: the pages of [2D](docs/packages/galerkin/piezoelectric.md) and [3D piezoelectricity](docs/packages/galerkin/piezoelectric3d.md) and of the [line solver](docs/packages/sipi/overview.md) state the measured charge error at large permittivity ratios, which no check reports.

## 한국어

- `galerkin`, `simcase`: **2D 정전기가 유전율 비가 큰 문제를 자릿수 손실 때문에 거부하지 않습니다.** 도체 전하를 `K V`로 구해 반올림 오차가 유전율에 비례해 커졌고, 올바른 평행판도 2차 요소에서는 비 `1e3`부터, 1차 요소에서는 `1e5`부터 거부했습니다. 이제 평면과 축대칭, NumPy·JAX·PyTorch 모두에서 전위 차로 구하고 같은 분해로 한 번 보정합니다. 결과는 반올림 수준에서 바뀝니다. 자유 잔차는 흐름 자체의 크기와 비교하므로 더 엄격하고, 정해 준 전위를 잃은 고정 노드는 거부합니다. 보정 때문에 작은 문제는 시간이 늡니다. 노드 14,641개의 1차 `capacitance_matrix` 한 번이 CPU 0.10초에서 0.15초로, 60 × 60 칸의 2차는 0.61초에서 0.74초로 늘었습니다([자세히](packages/galerkin/electrostatics.md)).
- `galerkin`, `sipi`: [2D 압전](packages/galerkin/piezoelectric.md), [3D 압전](packages/galerkin/piezoelectric3d.md), [선로 풀이](packages/sipi/overview.md) 문서에 유전율 비가 클 때 잰 전하 오차를 적었습니다. 이 오차를 알리는 검사는 없습니다.
