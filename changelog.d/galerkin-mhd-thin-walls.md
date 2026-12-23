# Added

## English

- `galerkin`: **Thin conducting walls for liquid-metal flow in a magnetic field, 2D and 3D.** `wall_sheet_conductance` of `solve_mhd_flow` and `solve_mhd_flow_3d` gives a boundary a wall that carries current along itself, round corners and into electrodes; the results have the wall current and the walls' heat. Registered before the code: manufactured flows, 3D ducts against the duct solver at Hartmann number 20 (pressure gradient within 1.7e-4), rotated problems, charge and power. **Registered, not met:** in 3D a wall of conductance ratio 1e-8 differs from no wall by 2.7e-4 (gate 1e-6), a mesh error; leave such a wall out. The [duct solver](docs/packages/galerkin/mhd_duct.md) can now mesh its solid walls (`solid_regions`), and the Hartmann number of a section with symmetry sides is that of the full section; `refsol.mhd_duct` gains `mhd_duct_with_thick_walls` and `mhd_pipe`. [Liquid-metal flow in a magnetic field](docs/packages/galerkin/mhd.md).

## 한국어

- `galerkin`: **자기장 속 액체금속 유동에 얇은 전도 벽이 생겼습니다(2D와 3D).** `solve_mhd_flow`와 `solve_mhd_flow_3d`의 `wall_sheet_conductance`를 주면 경계의 벽이 전류를 벽을 따라, 모서리를 돌아, 전극으로 나릅니다. 결과에 벽 전류와 벽의 발열이 있습니다. 코드보다 먼저 등록한 기준은 제조해, Hartmann 수 20의 3D 관로와 관로 해석기(압력 기울기 1.7e-4 이내), 돌린 문제, 전하와 전력입니다. **등록, 미충족:** 3D에서 전도비 1e-8인 벽은 벽 없음과 2.7e-4 다릅니다(기준 1e-6). 격자 오차이며, 그런 벽은 빼십시오. [관로 해석기](packages/galerkin/mhd_duct.md)는 이제 고체 벽을 격자로 나눌 수 있고(`solid_regions`), 대칭면이 있는 단면의 Hartmann 수는 전체 단면의 값입니다. `refsol.mhd_duct`에 `mhd_duct_with_thick_walls`와 `mhd_pipe`가 생겼습니다. [자기장 속 액체금속 유동](packages/galerkin/mhd.md).
