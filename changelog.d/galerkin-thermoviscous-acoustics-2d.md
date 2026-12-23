# Added

## English

- `galerkin`: **sound with viscous and thermal wall losses, planar and axisymmetric.** `galerkin.thermoviscous_acoustics.solve_thermoviscous_acoustics` solves the linearised Navier–Stokes, continuity and energy equations in the frequency domain, for narrow channels, microphones, perforated plates and hearing devices. `solve_boundary_layer_acoustics` replaces the boundary layers by a wall condition on the Helmholtz equation and needs no layer mesh. Both return the viscous, thermal, impedance-absorbed and input powers, and warn when the mesh or the geometry is outside their range. Registered before the code:
  - the complex wavenumber of slits and tubes from 0.05 to 30 boundary layers wide is within 1.7e-4 of the exact Kirchhoff mode, and the attenuation alone within 5.5e-4;
  - a pulsating and a translating sphere converge at order 3.9 to 3.3e-5;
  - with vanishing viscosity the field agrees with `acoustics3d` to 4.9e-4;
  - for a Helmholtz resonator the two models agree on the resonance to 0.05 % and on Q to 1.8 %.

  **Registered, not met:** the characteristic impedance at three boundary layers (4.4e-3 and 5.4e-3 against 2e-3), and the wavenumber of the 1 MHz tube (5.4e-5 against 5e-5), both on four elements across the duct. In a tube the wall condition's own error in the attenuation is 5.6 % at a radius of ten layers. [Thermoviscous acoustics](docs/packages/galerkin/thermoviscous_acoustics.md).
- `physmat`: registry quantities for it: `bulk_viscosity`, `thermal_dissipation`, `acoustic_input_power` and `impedance_absorbed_power` (each also `_per_depth`), `viscous_boundary_layer_thickness`, `thermal_boundary_layer_thickness` and `boundary_layer_resolution`.

## 한국어

- `galerkin`: **벽의 점성·열 손실이 있는 소리를 평면과 축대칭에서 풉니다.** `galerkin.thermoviscous_acoustics.solve_thermoviscous_acoustics`는 좁은 통로, 마이크, 타공판, 청각 기기를 위해 선형화한 Navier–Stokes 식, 연속 식, 에너지 식을 주파수 영역에서 풉니다. `solve_boundary_layer_acoustics`는 경계층을 Helmholtz 식의 벽 조건으로 바꾸므로 경계층 메시가 필요 없습니다. 둘 다 점성 손실, 열 손실, 임피던스 흡수, 입력 파워를 돌려주고, 메시나 형상이 범위를 벗어나면 경고합니다. 코드보다 먼저 등록한 기준의 결과:
  - 폭이 경계층의 0.05–30배인 슬릿과 관의 복소 파수는 정확한 Kirchhoff 모드와 1.7e-4 안에서, 감쇠만 보면 5.5e-4 안에서 맞습니다;
  - 맥동 구와 병진 구는 차수 3.9로 3.3e-5까지 수렴합니다;
  - 점성을 없애 가면 `acoustics3d`와 4.9e-4까지 일치합니다;
  - Helmholtz 공명기에서 두 모델의 공명 주파수는 0.05 %, Q는 1.8 % 안에서 맞습니다.

  **등록, 미충족:** 경계층 세 개 폭의 특성 임피던스(기준 2e-3에 4.4e-3과 5.4e-3), 1 MHz 관의 파수(기준 5e-5에 5.4e-5). 둘 다 관을 가로지르는 요소가 네 개일 때입니다. 관에서 벽 조건 자체의 감쇠 오차는 반지름이 경계층 열 개일 때 5.6 %입니다. [열점성 음향](packages/galerkin/thermoviscous_acoustics.md).
- `physmat`: 이를 위한 레지스트리 양을 더했습니다. `bulk_viscosity`, `thermal_dissipation`·`acoustic_input_power`·`impedance_absorbed_power`(각각 `_per_depth` 포함), `viscous_boundary_layer_thickness`, `thermal_boundary_layer_thickness`, `boundary_layer_resolution`.
