# Added

## English

- `galerkin`: **`galerkin.prestressed_modes3d.solve_prestressed_modes_3d`, natural frequencies of a 3D solid under the stress of static loads.** Tractions, a body force or a temperature change stiffen or soften the solid; the lowest frequency vanishes at the buckling load, and loads at or above it are refused. `unstable_static_modes` counts the modes in which the loads buckle the solid on the static supports alone; `static_displacement` and `static_stress` are the static solution. Linear and ten-node tetrahedra, with a count that no repeated mode is missing. Validated against a pinned Timoshenko beam under axial force (within 0.07 % in ω²) and an independent scikit-fem solution (1e-8). [Natural frequencies under static load](docs/packages/galerkin/prestressed_modes3d.md).

## 한국어

- `galerkin`: **정적 하중의 응력이 걸린 3D 고체의 고유진동수 `galerkin.prestressed_modes3d.solve_prestressed_modes_3d`.** 면력, 체적력, 온도 변화가 고체를 뻣뻣하게 하거나 무르게 합니다. 가장 낮은 진동수는 좌굴 하중에서 0이 되고, 그 이상의 하중은 거부합니다. `unstable_static_modes`는 정적 지지만으로는 하중이 이미 고체를 좌굴시킨 모드의 수이고, `static_displacement`와 `static_stress`는 정적 해입니다. 선형 사면체와 10절점 사면체를 받으며, 겹친 모드가 빠지지 않았는지 셉니다. 축력을 받는 핀 지지 Timoshenko 보(ω²에서 0.07 % 이내)와 독립 scikit-fem 해(1e-8)로 검증했습니다. [정적 하중을 받는 고유진동수](packages/galerkin/prestressed_modes3d.md).
