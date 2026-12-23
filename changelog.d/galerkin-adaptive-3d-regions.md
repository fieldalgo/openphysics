# Fixed

## English

- `galerkin`: `solve_steady_heat_adaptive_3d` accepts `thermal_conductivity` and `heat_source_density` as `{region name: value}`, as documented; both raised `AttributeError` before. Other results are unchanged. [Adaptive 3D heat](docs/packages/galerkin/adaptive3d.md).

## 한국어

- `galerkin`: `solve_steady_heat_adaptive_3d`가 문서대로 `thermal_conductivity`와 `heat_source_density`를 `{영역 이름: 값}`으로 받는다. 전에는 둘 다 `AttributeError`였다. 다른 결과는 그대로다. [적응 3D 열](packages/galerkin/adaptive3d.md).
