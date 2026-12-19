# Added

## English

- galerkin: **an optional Cartesian perfectly matched layer for 3D time-harmonic Maxwell**, `pml=PMLBox(...)` on `maxwell3d.solve_time_harmonic_electric_field_3d` and `scattering_matrix_3d` (Nédélec orders 1 and 2) and on `radiation3d.solve_edge_current_3d` (Whitney). `PMLBox` is the acoustics class, re-exported from `galerkin.maxwell3d`. A TE10 guide ended by the layer reflects as the continuum predicts (|S11| within 6.5e-3 of 0.1 at m = 12, order 1), and the dipole power gap g falls from 0.031–0.074 with the first-order condition to 0.007–0.012; the registered distance spread of the input power and the sphere-scattering gates are recorded as registered, not met. `pml=None` results are bit-identical to before. [3D Maxwell](docs/packages/galerkin/maxwell3d.md#perfectly-matched-layer), [radiated fields](docs/packages/galerkin/radiation3d.md#perfectly-matched-layer).

## 한국어

- galerkin: **3D 시간 조화 Maxwell에 선택적 직교 완전 정합층을 더합니다**. `maxwell3d.solve_time_harmonic_electric_field_3d`와 `scattering_matrix_3d`(Nédélec 1·2차), `radiation3d.solve_edge_current_3d`(Whitney)의 `pml=PMLBox(...)`입니다. `PMLBox`는 음향 클래스이며 `galerkin.maxwell3d`에서도 내보냅니다. 층으로 끝낸 TE10 도파관은 연속체 예측대로 반사하고(1차 m = 12에서 |S11|이 0.1과 6.5e-3 이내), 쌍극자 전력 차 g는 1차 조건의 0.031–0.074에서 0.007–0.012로 줄어듭니다. 등록한 입력 전력의 거리 산포와 구 산란 문턱은 등록했으나 미달로 기록합니다. `pml=None` 결과는 전과 비트 단위로 같습니다. [3D Maxwell](packages/galerkin/maxwell3d.md#완전-정합층pml), [방사장](packages/galerkin/radiation3d.md#완전-정합층pml).
