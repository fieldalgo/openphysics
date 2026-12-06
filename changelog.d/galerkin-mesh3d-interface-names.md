# Added

## English

- `galerkin`: **`Mesh3D.interface_names` keeps the name of the face group each interface came from.** `read_msh` and `from_mesher` store a surface group inside the mesh as `Mesh3D.interfaces[(a, b)]`, keyed by the regions on either side, and used to drop its own name: a Gmsh physical surface `"seam"` left no trace. They now fill `interface_names[(a, b)]` (`"seam"`, or meshine's `"die|mold"`), keyed like `interfaces`; `Mesh3D(..., interface_names=...)` takes it, refusing a key that is not an interface. `QuadraticMesh3D` and the cavity and moving-mesh solvers carry it into their copies of the mesh. Interfaces given without names, and meshes without interfaces, have `interface_names == {}`; `interfaces` is unchanged. [Tetrahedral mesh format](docs/packages/galerkin/mesh3d_format.md)

## 한국어

- `galerkin`: **`Mesh3D.interface_names`가 각 인터페이스가 온 면 그룹의 이름을 남깁니다.** `read_msh`와 `from_mesher`는 메시 안쪽 표면 그룹을 양쪽 영역을 키로 `Mesh3D.interfaces[(a, b)]`에 저장하면서 그룹 자체의 이름은 버렸습니다. Gmsh physical surface `"seam"`은 흔적이 남지 않았습니다. 이제 `interfaces`와 같은 키로 `interface_names[(a, b)]`(`"seam"`, meshine의 `"die|mold"`)를 채웁니다. `Mesh3D(..., interface_names=...)`도 이를 받으며 인터페이스가 아닌 키는 거부합니다. `QuadraticMesh3D`와 공동·이동 메시 솔버는 메시를 복사할 때 이를 함께 옮깁니다. 이름 없이 주어진 인터페이스와 인터페이스 없는 메시는 `interface_names == {}`이고, `interfaces`는 그대로입니다. [사면체 메시 형식](packages/galerkin/mesh3d_format.md)
