# Added

## English

- `simcase`: **`mesh.element_type: "hexahedron"` solves `mechanics.elasticity3d`, `mechanics.thermoelastic3d` and `mechanics.modes3d` documents on a grid of hexahedra**, 8 nodes a cell at `element_order` 1 and 27 at 2, for components of boxes, slab layers and rectangular extrudes. A clamped plate 40 times as long as thick gives its first frequency within 0.1 % at a size where the tetrahedra of the same document are 118 % high. No meshloom is needed. A shape the grid cannot follow is refused by the feature's name, and so is the key in every other type; documents without it give the same arrays as before. Beside the cell-mean stress, `corner_stress` gives the stress at the corners of each cell, which keeps the bending inside it; `W-CELL-MEAN-STRESS` warns when fewer than 6 cells lie across a body that bends. The key is not taken by `results.derived` and `simcase export` yet. [When to use it and its limits](docs/packages/simcase/mechanics_elasticity3d.md#hexahedra).
- `galerkin`: `solve_elasticity_hex_3d` and `solve_thermoelasticity_hex_3d` take `direct_fallback`, as the tetrahedral solves do, and `QuadraticHexMesh3D` has `lift_faces`. Their results have `corner_stress`. `slender_solid3d.cells_across` counts the cells across a body that bends.
- `simcase`: `estimate_hexahedra3d` gives the exact numbers of cells and nodes of a hexahedral document without building its grid, `quadratic_hexahedra3d` the 27-node mesh of a grid, and `von_mises` the von Mises stress of stress tensors.

## 한국어

- `simcase`: **`mesh.element_type: "hexahedron"`이면 `mechanics.elasticity3d`, `mechanics.thermoelastic3d`, `mechanics.modes3d` 문서를 육면체 격자에서 풉니다.** `element_order` 1은 셀마다 8절점, 2는 27절점이고, 상자, 전면 층, 사각 단면 extrude로 된 구성 요소가 대상입니다. 길이가 두께의 40배인 한쪽 고정 판에서, 같은 문서의 사면체가 첫 진동수를 118 % 높게 내는 크기에 육면체는 0.1 % 안입니다. meshloom이 필요 없습니다. 격자로 만들 수 없는 형상은 피처 이름을 대며 거부하고, 다른 모든 종류도 이 키를 거부합니다. 키가 없는 문서의 배열은 전과 같습니다. 셀 평균 응력 곁에 셀 꼭짓점의 응력 `corner_stress`를 함께 저장해 셀 안의 굽힘이 보이고, 휘는 물체의 두께에 셀이 6개보다 적으면 `W-CELL-MEAN-STRESS`가 경고합니다. `results.derived`, `simcase export`는 아직 받지 않습니다. [쓸 때와 한계](packages/simcase/mechanics_elasticity3d.md#육면체).
- `galerkin`: `solve_elasticity_hex_3d`와 `solve_thermoelasticity_hex_3d`가 사면체 풀이처럼 `direct_fallback`을 받고, `QuadraticHexMesh3D`에 `lift_faces`가 있습니다. 결과에는 `corner_stress`가 있습니다. `slender_solid3d.cells_across`는 휘는 물체의 두께에 걸친 셀을 셉니다.
- `simcase`: `estimate_hexahedra3d`는 육면체 문서의 격자를 만들지 않고 셀과 절점의 정확한 수를, `quadratic_hexahedra3d`는 격자의 27절점 메시를, `von_mises`는 응력 텐서의 von Mises 응력을 줍니다.
