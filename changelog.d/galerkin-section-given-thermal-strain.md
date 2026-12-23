# Fixed

## English

- `galerkin`: **`section_resultant` uses a given `thermal_strain`; its values change.** With `thermal_strain` passed to `solve_thermoelasticity_3d` or `ThermoelasticOperator3D.solve`, the displacement and element stress used it, but the section force and moment were computed from α(T − Tref). A clamped cube with a stress of −2.5 MPa in every element reported a section force of 0. Section values of such calls change, also when the given strain is α(mean T − Tref): they are now those of the constant element stress, and differ by the temperature variation inside the elements. Displacements, strains, element stresses and every call without `thermal_strain` are the same bytes. simcase does not take section resultants. Checked against separately cut polygons and the `elasticity_tensor` path. [3D thermoelasticity](docs/packages/galerkin/thermoelasticity3d.md).

## 한국어

- `galerkin`: **`section_resultant`가 직접 준 `thermal_strain`을 씁니다. 값이 바뀝니다.** `solve_thermoelasticity_3d`나 `ThermoelasticOperator3D.solve`에 `thermal_strain`을 주면 변위와 요소 응력은 그 값을 썼지만, 단면의 힘과 모멘트는 α(T − Tref)로 계산했습니다. 모든 요소의 응력이 −2.5 MPa인 완전 구속 정육면체에서 단면 합력이 0이었습니다. 이런 호출의 단면 값이 바뀝니다. 준 변형률이 α(평균 T − Tref)일 때도 이제 요소 상수 응력의 값이므로, 요소 안 온도 변화만큼 달라집니다. 변위, 변형률, 요소 응력과 `thermal_strain`을 주지 않는 모든 호출은 바이트까지 같습니다. simcase는 단면 합력을 쓰지 않습니다. 따로 자른 다각형과 `elasticity_tensor` 경로로 확인했습니다. [3D 열탄성](packages/galerkin/thermoelasticity3d.md).
