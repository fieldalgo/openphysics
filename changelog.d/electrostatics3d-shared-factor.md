# Changed

## English

- `galerkin`, `simcase`: **an `em.electrostatics3d` document with a `capacitance_matrix` is factored once, not twice.** The solve and the matrix hold the same nodes in the same dielectric, so they now share one stiffness matrix and one SuperLU factor; every number is the same, bit for bit. In `galerkin`, `ElectrostaticFactor3D` passed as `shared_factor` to `solve_electrostatics_3d` and `capacitance_matrix_3d` does this for any caller; another or changed mesh or another permittivity is refused ([details](docs/packages/galerkin/electrostatics_3d.md)).

## 한국어

- `galerkin`, `simcase`: **`capacitance_matrix`가 있는 `em.electrostatics3d` 문서를 두 번이 아니라 한 번만 분해합니다.** 풀이와 행렬은 같은 유전체에서 같은 노드를 고정하므로, 이제 강성 행렬 하나와 SuperLU 분해 하나를 함께 씁니다. 모든 숫자는 비트까지 같습니다. `galerkin`에서는 `ElectrostaticFactor3D`를 `solve_electrostatics_3d`와 `capacitance_matrix_3d`에 `shared_factor`로 주면 누구나 이렇게 쓸 수 있고, 메시가 다르거나 바뀌었거나 유전율이 다르면 거부합니다([자세히](packages/galerkin/electrostatics_3d.md)).
