# Added

## English

- `simcase`, `galerkin`: **`element_order: 2` for `mechanics.modes3d`**: natural frequencies on ten-node tetrahedra, which do not lock in bending, up to 76,000 unknowns. The first bending frequency of a slender cantilever is 0.09 % off on 12 mm elements, where linear tetrahedra of 4 mm are 15.5 % off. `galerkin.structural_modes3d.solve_structural_modes_3d` takes a `QuadraticMesh3D`. Studio runs such documents and shows the modes at the vertices. Results on linear tetrahedra are unchanged to the bit. [Element order](docs/packages/simcase/mechanics_modes3d.md#element-order).

## 한국어

- `simcase`, `galerkin`: **`mechanics.modes3d`의 `element_order: 2`**: 굽힘에서 잠기지 않는 10절점 사면체에서 미지수 76,000개까지 고유진동수를 구합니다. 가느다란 외팔보의 첫 굽힘 진동수는 12 mm 요소에서 0.09 % 벗어납니다. 4 mm 선형 사면체는 15.5 % 벗어납니다. `galerkin.structural_modes3d.solve_structural_modes_3d`가 `QuadraticMesh3D`를 받습니다. Studio도 이런 문서를 실행해 모드를 꼭짓점에서 보입니다. 선형 사면체의 결과는 비트까지 그대로입니다. [요소 차수](packages/simcase/mechanics_modes3d.md#요소-차수).
