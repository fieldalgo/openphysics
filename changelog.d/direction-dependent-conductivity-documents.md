# Added

## English

- `simcase`: `thermal_conductivity` as three values along the material axes, turned per region by `material_axes`, in `thermal.steady3d`, `thermal.transient3d` and `mechanics.thermoelastic3d`. Other kinds, temperature tables, radiation and natural convection are refused by name with it.
- `simcase`: the summary of a moisture run gives a diffusion coefficient of three values with its unit.
- `galerkin.thermal3d`: `solve_steady_heat_3d(element_order=2)` takes a symmetric conductivity tensor, alone or per region.

## 한국어

- `simcase`: `thermal.steady3d`, `thermal.transient3d`, `mechanics.thermoelastic3d`가 재료 축을 따른 `thermal_conductivity` 값 셋을 받습니다. 축은 `material_axes`로 영역마다 돌립니다. 다른 종류의 물리와, 온도 표, 복사, 자연 대류와 함께 주는 것은 이름을 들어 거부합니다.
- `simcase`: 수분 계산의 요약이 값 셋인 확산 계수를 단위와 함께 적습니다.
- `galerkin.thermal3d`: `solve_steady_heat_3d(element_order=2)`이 대칭 열전도율 텐서를 단독으로 또는 영역별로 받습니다.
