# Added

## English

- `galerkin`: **`induction_flux_density_3d` and `induction_port_impedance_3d` in `galerkin.induction_heating3d`.** The magnetic flux density of a port drive, (T, 3) complex T, and the port impedance matrix, (p, p) complex ohm, of a 3D eddy-current result, each converted once to the public `exp(-i omega t)` (`R - i omega L`). simcase's `em.induction_heating3d` now reads its flux density and coil impedance through them instead of galerkin's private convention module; its saved values are byte-identical. [3D induction heating](docs/packages/galerkin/induction_heating_3d.md).

## 한국어

- `galerkin`: **`galerkin.induction_heating3d`의 `induction_flux_density_3d`와 `induction_port_impedance_3d`.** 3D 와전류 결과에서 포트 구동의 자속 밀도((T, 3) 복소, T)와 포트 임피던스 행렬((p, p) 복소, ohm)을 공개 규약 `exp(-i omega t)`(`R - i omega L`)로 한 번 바꿔 돌려줍니다. simcase의 `em.induction_heating3d`는 이제 galerkin의 비공개 규약 모듈 대신 이 두 함수로 자속 밀도와 코일 임피던스를 읽고, 저장 값은 바이트까지 같습니다. [3D 유도 가열](packages/galerkin/induction_heating_3d.md).
