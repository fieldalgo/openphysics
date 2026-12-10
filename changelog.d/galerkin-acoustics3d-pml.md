# Added

## English

- `galerkin`: **a Cartesian perfectly matched layer for `galerkin.acoustics3d`.** `solve_acoustic_pressure_3d(..., pml=PMLBox(...))` stretches the coordinates outside an inner box, s = 1 + i sigma / omega with a quadratic sigma profile per side, including the edges and corners where layers overlap. A velocity face may cross layers tangential to it. Without `pml` the matrices and solutions are unchanged bit for bit. physmat gains `pml_absorption_rate`. [3D acoustics](docs/packages/galerkin/acoustics3d.md).

## 한국어

- `galerkin`: **`galerkin.acoustics3d`의 직교 완전 정합층.** `solve_acoustic_pressure_3d(..., pml=PMLBox(...))`는 안쪽 상자 밖의 좌표를 면마다 2차 sigma 분포로 s = 1 + i sigma / omega만큼 늘이며, 층이 겹치는 모서리와 꼭짓점도 다룹니다. 속도 면은 자기에게 접선인 층을 가로질러도 됩니다. `pml`이 없으면 행렬과 해는 비트 단위로 그대로입니다. physmat에 `pml_absorption_rate`가 더해집니다. [3D 음향](packages/galerkin/acoustics3d.md).
