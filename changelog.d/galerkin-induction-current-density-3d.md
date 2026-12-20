# Added

## English

- `galerkin`: **`induction_current_density_3d` in `galerkin.induction_heating3d`.** It returns the current density σE of a 3D eddy-current result's port drive: (T, 3) complex A/m² at the tetrahedron centroids, converted once to the public `exp(-i omega t)`, with the conductivity checked as for the loss. simcase's `em.eddy_current3d` reads its current density through it. [3D induction heating](docs/packages/galerkin/induction_heating_3d.md).

## 한국어

- `galerkin`: **`galerkin.induction_heating3d`의 `induction_current_density_3d`.** 3D 와전류 결과의 포트 구동에서 전류 밀도 σE를 돌려줍니다: 사면체 무게중심의 (T, 3) 복소 A/m²이며, 공개 규약 `exp(-i omega t)`로 한 번 바꾸고 전도도는 손실과 같이 확인합니다. simcase의 `em.eddy_current3d`는 이 함수로 전류 밀도를 읽습니다. [3D 유도 가열](packages/galerkin/induction_heating_3d.md).
