# Added

## English

- `galerkin`: **`galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d`, the harmonic response of a 3D solid under the stress of static loads.** `static_load` holds the constant tractions, body force or temperature that give the stress; `traction` and `body_force_density` are the harmonic amplitudes, real or complex, with mass and stiffness damping. The resonances stand at the frequencies of `solve_prestressed_modes_3d`. The result holds the vibration alone, and the static solution apart from it. Stiffness damping multiplies the elastic stiffness and not the stiffness of the static stress. Linear and ten-node tetrahedra. Validated against a pinned Timoshenko beam under axial force (within 1 % in amplitude up to 0.9 of the buckling load, at 10 % or more from the first resonance) and an independent scikit-fem solution (1e-8). [Harmonic response under static load](docs/packages/galerkin/prestressed_harmonic3d.md).

## 한국어

- `galerkin`: **정적 하중의 응력이 걸린 3D 고체의 조화 응답 `galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d`.** `static_load`에 응력을 주는 변하지 않는 면력, 체적력, 온도를 주고, `traction`과 `body_force_density`에 조화 하중의 진폭을 실수나 복소수로 줍니다. 질량 감쇠와 강성 감쇠를 받습니다. 공진은 `solve_prestressed_modes_3d`의 진동수에 섭니다. 결과는 진동만의 값이고 정적 해는 따로 있습니다. 강성 감쇠는 탄성 강성에만 곱하고 정적 응력의 강성에는 곱하지 않습니다. 선형 사면체와 10절점 사면체를 받습니다. 축력을 받는 핀 지지 Timoshenko 보(좌굴 하중의 0.9배까지, 첫 공진에서 10 % 떨어진 곳까지 진폭 1 % 이내)와 독립 scikit-fem 해(1e-8)로 검증했습니다. [정적 하중을 받는 조화 응답](packages/galerkin/prestressed_harmonic3d.md).
