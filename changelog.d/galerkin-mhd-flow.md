# Added

## English

- `galerkin`: **Steady liquid-metal flow in a given magnetic field, 2D and 3D (low magnetic Reynolds number).** `galerkin.mhd.solve_mhd_flow` and `galerkin.mhd3d.solve_mhd_flow_3d` solve laminar flow together with the induced current, which is conserved in every cell, with insulating walls, electrodes and floating perfect conductors. Registered before the code: manufactured flows, Hartmann flow, 3D ducts against series solutions at Hartmann number 20 (pressure gradient within 1e-3) and the power balance. **Registered, not met:** the velocity in the channel on the registered mesh (1.6e-3, gate 1e-3; 3.2e-4 refined once). Direct solves only, so Hartmann numbers of some tens in 3D; no thin conducting walls, heat, turbulence or induced field. [Liquid-metal flow in a magnetic field](docs/packages/galerkin/mhd.md).

## 한국어

- `galerkin`: **주어진 자기장 속 액체금속의 정상 유동(2D와 3D, 저자기 레이놀즈수)이 생겼습니다.** `galerkin.mhd.solve_mhd_flow`와 `galerkin.mhd3d.solve_mhd_flow_3d`가 층류를 유도 전류와 함께 풉니다. 전류는 모든 셀에서 보존되고, 절연 벽, 전극, 떠 있는 완전 도체를 쓸 수 있습니다. 코드보다 먼저 등록한 기준은 제조해, Hartmann 유동, Hartmann 수 20의 3D 관로와 급수해(압력 기울기 1e-3 이내), 전력 수지입니다. **등록, 미충족:** 등록한 격자에서 채널의 속도(1.6e-3, 기준 1e-3, 한 번 세분하면 3.2e-4). 직접 풀이만 있어 3D의 Hartmann 수는 수십 정도이고, 얇은 전도 벽, 열, 난류, 유도 자기장은 없습니다. [자기장 속 액체금속 유동](packages/galerkin/mhd.md).
