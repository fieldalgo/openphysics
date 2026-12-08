# Added

## English

- `galerkin`: **second-order Nédélec elements for `galerkin.maxwell3d`.** `element_order=2` on `solve_time_harmonic_electric_field_3d` and `scattering_matrix_3d` uses first-kind degree-2 edge elements (two functions per edge and two per face); first order is unchanged. [Driven 3D electric field, second order](docs/packages/galerkin/maxwell3d.md#second-order).

## 한국어

- `galerkin`: **`galerkin.maxwell3d`의 2차 Nédélec 요소.** `solve_time_harmonic_electric_field_3d`와 `scattering_matrix_3d`에 `element_order=2`를 주면 첫째 종류 2차 모서리 요소(모서리마다 함수 둘, 면마다 둘)를 씁니다. 1차는 바뀌지 않습니다. [구동 3D 전기장, 2차](packages/galerkin/maxwell3d.md#2차).
