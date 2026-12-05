# Fixed

## English

- `galerkin`: **`from_mesher` keeps gmshio's `interior_faces` as `Mesh3D.interfaces`.** `gmshio.to_fem3d` keeps surface groups that lie inside the mesh (such as the `"die|mold"` groups of meshine's `write_msh(interfaces=True)`) apart in `interior_faces`, and `from_mesher` dropped them: a meshine stack read through gmshio came back with `interfaces == {}`. Each such group is now stored as `Mesh3D.interfaces[(a, b)]`, with `a` and `b` the sorted names of the regions on either side of its faces (taken from the two tetrahedra, not from the group name, which may contain `|` inside a region name) and the faces wound from `a` to `b`, as meshine's `TetMesh.interfaces`; for the stack this gives meshine's own interfaces face for face. The group name is not kept. A group with one region on both sides of a face, with faces between several pairs, or sharing its pair with another group raises `ValueError`. [Tetrahedral mesh format](docs/packages/galerkin/mesh3d_format.md)

## 한국어

- `galerkin`: **`from_mesher`가 gmshio의 `interior_faces`를 `Mesh3D.interfaces`로 보존합니다.** `gmshio.to_fem3d`는 메시 안쪽에 있는 표면 그룹(meshine `write_msh(interfaces=True)`의 `"die|mold"` 그룹 등)을 `interior_faces`에 따로 두는데, `from_mesher`는 이를 버렸습니다. 그래서 gmshio로 읽은 meshine 적층 메시는 `interfaces == {}`로 돌아왔습니다. 이제 이런 그룹을 `Mesh3D.interfaces[(a, b)]`로 저장합니다. `a`와 `b`는 면 양쪽 영역의 이름을 정렬한 것이고(그룹 이름이 아니라 두 사면체에서 얻으므로, 영역 이름 안에 `|`가 있어도 됩니다), 면은 meshine `TetMesh.interfaces`처럼 `a`에서 `b` 방향으로 감깁니다. 적층 메시에서는 meshine 자체의 인터페이스와 면 하나하나까지 같습니다. 그룹 이름은 남지 않습니다. 어떤 면의 양쪽이 같은 영역인 그룹, 여러 영역 쌍에 걸친 그룹, 다른 그룹과 쌍을 함께 쓰는 그룹은 `ValueError`를 냅니다. [사면체 메시 형식](packages/galerkin/mesh3d_format.md)
