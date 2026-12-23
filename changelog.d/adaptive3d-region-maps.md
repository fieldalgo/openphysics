# Fixed

## English

- `galerkin`: **`solve_steady_heat_adaptive_3d` accepts the `{region name: value}` maps it documents.** A map for `thermal_conductivity` or `heat_source_density` raised `AttributeError: 'Mesh3D' object has no attribute 'triangles'`; numbers were not affected. [Adaptive 3D heat](docs/packages/galerkin/adaptive3d.md).

## 한국어

- `galerkin`: **`solve_steady_heat_adaptive_3d`가 문서에 적힌 `{영역 이름: 값}` 표를 받습니다.** `thermal_conductivity`나 `heat_source_density`에 표를 주면 `AttributeError: 'Mesh3D' object has no attribute 'triangles'`가 났습니다. 숫자를 준 계산은 영향이 없었습니다. [적응형 3D 열전도](packages/galerkin/adaptive3d.md).
