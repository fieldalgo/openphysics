# Fixed

## English

- Docs: **the galerkin overview describes what `read_msh` returns for a tetrahedral mesh.** It said that the 3D path returned only boundary node sets and that regions and tagged faces were follow-up work; `read_msh` has returned physical volumes as regions and physical surfaces as `tagged_faces` for some time, and now surface groups inside the mesh as `interfaces`. The overview (English and Korean) and the `galerkin.gmsh` module docstring say so. [galerkin](docs/packages/galerkin/overview.md)

## 한국어

- 문서: **galerkin 개요가 사면체 메시에 대해 `read_msh`가 돌려주는 것을 바르게 설명합니다.** 개요는 3D 경로가 경계 절점 집합만 돌려주고 영역과 태그된 면은 후속 작업이라고 했습니다. 하지만 `read_msh`는 이미 physical volume을 영역으로, physical surface를 `tagged_faces`로 돌려주었고, 이제 메시 안쪽 표면 그룹도 `interfaces`로 돌려줍니다. 개요(영어·한국어)와 `galerkin.gmsh` 모듈 docstring이 이를 적습니다. [galerkin](packages/galerkin/overview.md)
