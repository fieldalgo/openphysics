# Added

## English

- galerkin: **stress intensity factors along a 3D crack front**. `galerkin.fracture3d.crack_front_integrals` returns J, K_I, K_II and K_III at every vertex of the front of a planar crack, given as a slit in a P1 or P2 tetrahedral mesh. The values are averages along the front over a window you can set (`front_averaging_length`); those of single vertices are in the `vertex_` fields. Curved, closed and several fronts are supported, and overlapping crack faces (K_I < 0) are marked and warned about, and so are linear tetrahedra, whose K is far less accurate. No mesh is made or changed. [3D crack front](docs/packages/galerkin/fracture3d.md).
- galerkin: **fatigue crack growth life**. `galerkin.crack_growth.crack_growth_life` integrates the Paris law over the rainflow cycles of a load history from a table of K values, with an optional threshold, fracture toughness and Walker correction, and says whether the crack reached the last length, broke or stopped. It warns when K and the material constants look like different units, for example a table in MPa m^(1/2). [Crack growth](docs/packages/galerkin/crack_growth.md).

## 한국어

- galerkin: **3D 균열 앞면을 따른 응력 확대 계수**. `galerkin.fracture3d.crack_front_integrals`는 P1·P2 사면체 메시의 슬릿으로 준 평면 균열에서 앞면 꼭짓점마다 J, K_I, K_II, K_III를 구합니다. 값은 앞면을 따라 평균한 것이고 창의 폭은 `front_averaging_length`로 정합니다. 꼭짓점 하나의 값은 `vertex_` 필드에 있습니다. 휜 앞면, 닫힌 앞면, 여러 앞면을 지원하고, 균열면이 겹치는 곳(K_I < 0)은 표시하고 경고합니다. K가 훨씬 부정확한 1차 사면체에도 경고합니다. 메시를 만들거나 바꾸지 않습니다. [3D 균열 앞면](packages/galerkin/fracture3d.md).
- galerkin: **피로 균열 진전 수명**. `galerkin.crack_growth.crack_growth_life`는 K 표와 하중 이력의 rainflow 주기로 Paris 법칙을 적분합니다. 문턱, 파괴 인성, Walker 보정을 고를 수 있고, 마지막 길이에 닿았는지, 파괴되었는지, 멈췄는지를 알려 줍니다. K와 재료 상수의 단위가 달라 보이면(예: MPa m^(1/2)로 적은 표) 경고합니다. [균열 진전](packages/galerkin/crack_growth.md).
