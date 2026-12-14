# Added

## English

- `galerkin`: **`solve_thermoelasticity_3d` takes values per tetrahedron.** `youngs_modulus` and `poisson_ratio` may be `(T,)` arrays, and so may `solve_transient_heat_3d`'s `volumetric_heat_capacity`; other properties still take a number or a mapping by region. On linear tetrahedra, `thermal_strain` (`(T,)`) gives each tetrahedron its free strain in place of α(mean(T) − Tref). Given as α(mean(T) − Tref), it reproduces the scalar result to the bit. [3D thermoelasticity](docs/packages/galerkin/thermoelasticity3d.md).
- `simcase`: **`solve_linear_elastic3d` takes a modulus per tetrahedron and `thermal_strain`**, which the force and work checks use too. This is how a modulus and an instantaneous expansion coefficient that depend on temperature reach the solver.

## 한국어

- `galerkin`: **`solve_thermoelasticity_3d`가 사면체별 값을 받습니다.** `youngs_modulus`와 `poisson_ratio`, 그리고 `solve_transient_heat_3d`의 `volumetric_heat_capacity`는 `(T,)` 배열일 수 있습니다. 다른 물성값은 여전히 수나 영역별 매핑만 받습니다. 선형 사면체에서 `thermal_strain`(`(T,)`)은 α(mean(T) − Tref) 대신 각 사면체의 자유 변형률을 줍니다. α(mean(T) − Tref)로 주면 스칼라 입력의 결과를 비트까지 재현합니다. [3D 열탄성](packages/galerkin/thermoelasticity3d.md).
- `simcase`: **`solve_linear_elastic3d`가 사면체별 탄성계수와 `thermal_strain`을 받고**, 힘과 일 검사도 이를 씁니다. 온도에 따라 달라지는 탄성계수와 순간 팽창계수가 이렇게 풀이에 들어갑니다.
