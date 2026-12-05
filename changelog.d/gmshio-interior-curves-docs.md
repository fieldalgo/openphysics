# Changed

## English

- `gmshio`: **The documentation says how `to_fem2d` treats a physical curve inside the mesh, and why `to_fem3d` does not split a mixed surface group.** A curve whose every segment is shared by two triangles stays in `boundary_edges` and `boundary_nodes`, as in galerkin's own `.msh` reader; its nodes can hold a prescribed value, and galerkin's solvers refuse natural conditions on it. A surface group mixing interior and exterior triangles stays a boundary group that `galerkin.from_mesher` refuses, because splitting it would drop part of its nodes. A test on a Gmsh mesh of two squares pins the 2D behaviour; no output changes. [gmshio](docs/packages/gmshio/overview.md#usage)

## 한국어

- `gmshio`: **문서가 `to_fem2d`가 메시 안의 physical curve를 어떻게 다루는지, `to_fem3d`가 섞인 surface 그룹을 왜 나누지 않는지 설명합니다.** 모든 선분이 두 삼각형에 공유되는 curve는 galerkin 자체 `.msh` 판독기처럼 `boundary_edges`와 `boundary_nodes`에 남습니다. 그 절점에는 값을 지정할 수 있고, galerkin 솔버는 그 위의 자연 조건을 거부합니다. 내부와 외부 삼각형이 섞인 surface 그룹은 경계 그룹으로 남아 `galerkin.from_mesher`가 거부합니다. 나누면 절점 일부가 빠지기 때문입니다. Gmsh로 만든 두 정사각형 메시 시험이 2D 동작을 고정하며, 출력은 바뀌지 않습니다. [gmshio](packages/gmshio/overview.md#사용법)
