# Fixed

## English

- `galerkin`: **a 2D mesh refuses a repeated region name.** `Mesh(region_names=["a", "b", "a"])` was accepted, and several functions then gave the material, the current or the magnet to the first part only, without a word: magnetostatics (conductors, `magnetic_material`, `permanent_magnet`, `magnetic_force`), windings in `circuit_eddy_current`, `core_loss`, `insulator_regions` of the semiconductor solver, `porous_regions` in electrochemistry, `mode_confinement_factor`, `region_submesh` of `conjugate_heat` and `fsi`, and `split_mesh_at_interface`. If you built a 2D mesh with a repeated name, compute those results again. Parts with one name are one region: give their triangles the same number. `layered_rectangle_mesh`, `layered_annulus_mesh` and `disk_mesh` now do that for layers of one name. The 3D meshes refused repeated names already, and documents never made such a mesh. [Meshes](docs/packages/galerkin/overview.md).

## 한국어

- `galerkin`: **2D 메시가 되풀이된 영역 이름을 거부합니다.** 전에는 `Mesh(region_names=["a", "b", "a"])`를 받아들였고, 몇몇 함수는 재료, 전류, 자석을 첫 부분에만 주면서 아무 말도 하지 않았습니다. 정자기(도체, `magnetic_material`, `permanent_magnet`, `magnetic_force`), `circuit_eddy_current`의 권선, `core_loss`, 반도체 풀이의 `insulator_regions`, 전기화학의 `porous_regions`, `mode_confinement_factor`, `conjugate_heat`와 `fsi`의 `region_submesh`, `split_mesh_at_interface`가 그랬습니다. 이름이 되풀이된 2D 메시를 만들어 썼다면 그 결과를 다시 계산하십시오. 이름이 같은 부분들은 한 영역이므로 삼각형에 같은 번호를 주면 됩니다. `layered_rectangle_mesh`, `layered_annulus_mesh`, `disk_mesh`는 이제 같은 이름의 층을 스스로 묶습니다. 3D 메시는 전부터 거부했고, 문서는 그런 메시를 만들지 않았습니다. [메시](packages/galerkin/overview.md).
