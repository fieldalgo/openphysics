# Added

## English

- `galerkin`: **Symmetry planes for liquid-metal flow in 3D, and a duct that leaves a magnet compared with an independent solver.** `velocity_symmetry` of `solve_mhd_flow_3d` models a half or a quarter of a duct. At Hartmann number 20, with insulating and conducting walls, the pressure drop where the field ends agrees within 1.0e-4 and its 3D part within 4.0e-4 with a finite volume solver written for the comparison. **Registered, not met:** at Hartmann number 50 the largest velocity error is 9.1e-3 and 1.1e-2 on the registered mesh (gate 5e-3); the pressure gradient is within 2.0e-4. [Liquid-metal flow in a magnetic field](docs/packages/galerkin/mhd.md#a-duct-that-leaves-a-magnet-3d).

## 한국어

- `galerkin`: **3D 액체금속 유동에 대칭면이 생겼고, 자석을 빠져나가는 관로를 독립 해석기와 비교했습니다.** `solve_mhd_flow_3d`의 `velocity_symmetry`로 관로의 절반이나 1/4만 풀 수 있습니다. Hartmann 수 20에서 절연 벽과 전도 벽 모두, 자기장이 끝나는 곳의 압력 강하는 비교용으로 만든 유한체적 해석기와 1.0e-4, 그 가운데 3D 몫은 4.0e-4 안에서 맞습니다. **등록, 미충족:** Hartmann 수 50에서 등록한 격자의 속도 최대 오차는 9.1e-3과 1.1e-2입니다(기준 5e-3). 압력 기울기는 2.0e-4 안입니다. [자기장 속 액체금속 유동](packages/galerkin/mhd.md#자석을-빠져나가는-관로3d).
