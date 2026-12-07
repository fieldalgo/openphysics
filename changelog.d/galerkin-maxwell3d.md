# Added

## English

- `galerkin`: **driven 3D time-harmonic electric field, `galerkin.maxwell3d`.** Lowest-order Nédélec tetrahedra for curl curl E - k0^2 eps_r E = 0 (exp(-i omega t), mu_r = 1) with lossy permittivity per region, perfect-conductor walls, first-order absorbing faces and rectangular TE10 ports; `solve_time_harmonic_electric_field_3d` returns the field and the driven column of S, `scattering_matrix_3d` the whole S matrix. [Driven 3D electric field](docs/packages/galerkin/maxwell3d.md).

## 한국어

- `galerkin`: **구동 3D 시간 조화 전기장 `galerkin.maxwell3d`.** 최저차 Nédélec 사면체에서 curl curl E - k0^2 eps_r E = 0(exp(-i omega t), mu_r = 1)을 풉니다. 영역별 손실 유전율, 완전 도체 벽, 1차 흡수 면, 직사각 TE10 포트를 지원합니다. `solve_time_harmonic_electric_field_3d`는 장과 구동 포트의 S 열을, `scattering_matrix_3d`는 S 행렬 전체를 돌려줍니다. [구동 3D 전기장](packages/galerkin/maxwell3d.md).
