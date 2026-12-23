# Added

## English

- `galerkin`: **boundary forces without the neighbouring faces' share.** `fluid_boundary_force_3d` takes the flow's `prescribed_velocity` and `traction` as keywords; given them, it takes the other faces' share out at the nodes the tags share with them, as the 3D coupling does for its interface force (a traction's load, the discrete traction of a prescribed-velocity face). Without them it sums the residual as before. `thin_cell_ratio_3d` gives the measure of the thin-solid warning. [Steady 3D FSI](docs/packages/galerkin/fsi3d.md#discretization-and-solution).

## 한국어

- `galerkin`: **이웃 면의 몫을 뺀 경계 힘.** `fluid_boundary_force_3d`가 유동의 `prescribed_velocity`와 `traction`을 키워드로 받습니다. 주면 3D 연성이 경계면 힘에서 하듯 태그가 다른 면과 공유하는 절점에서 그 면의 몫(견인력 하중, 처방 속도 면의 이산 견인력)을 뺍니다. 주지 않으면 전처럼 잔차를 모읍니다. `thin_cell_ratio_3d`는 얇은 고체 경고의 척도를 줍니다. [정상 3D FSI](packages/galerkin/fsi3d.md#이산화와-풀이).
