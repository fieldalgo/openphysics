# Fixed

## English

- `galerkin`: **a 2D triangle that belongs to no region is refused where a value per region is given.** `read_msh` gives region number -1 to triangles of a surface outside every physical group. `Mesh.by_region` and the region tables of `relative_permeability` and `current_density` in the 2D magnetic solvers gave such a triangle the value of the last region, without a word; the rotating machine solver gave it air, and the reduced basis no conductivity. The region tables of the weak form terms gave it the last region's value too, `solve_drift_diffusion` with `insulator_regions` took it for semiconductor, and `region_submesh` of `conjugate_heat` and `fsi` left it out and called the rim of the hole the interface. A region table of `diffusion_coefficient` in species transport gave it the last region's value. If you read a 2D Gmsh mesh with a surface in no physical group and used a table per region, compute those results again. The message says how many triangles are concerned. [Meshes](docs/packages/galerkin/overview.md).

## 한국어

- `galerkin`: **영역별 값을 줄 때 어느 영역에도 속하지 않은 2D 삼각형을 거부합니다.** `read_msh`는 물리 그룹 밖 표면의 삼각형에 영역 번호 -1을 줍니다. `Mesh.by_region`, 그리고 2D 자기장 풀이의 `relative_permeability`·`current_density` 영역 표는 그런 삼각형에 아무 말 없이 마지막 영역의 값을 주었습니다. 회전기 풀이는 공기로 보았고, 축소 기저는 열전도율을 주지 않았습니다. 약형식 항의 영역 표도 마지막 영역의 값을 주었고, `insulator_regions`를 쓴 `solve_drift_diffusion`은 반도체로 보았으며, `conjugate_heat`와 `fsi`의 `region_submesh`는 그 삼각형을 빼고 구멍의 가장자리를 경계면이라고 했습니다. 화학종 수송의 `diffusion_coefficient` 영역 표도 마지막 영역의 값을 주었습니다. 물리 그룹에 없는 표면이 있는 2D Gmsh 메시를 읽어 영역별 표를 썼다면 그 결과를 다시 계산하십시오. 메시지가 해당 삼각형의 수를 알려 줍니다. [메시](packages/galerkin/overview.md).
