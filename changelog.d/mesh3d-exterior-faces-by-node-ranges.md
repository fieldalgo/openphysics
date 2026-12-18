# Changed

## English

- `galerkin`: **`Mesh3D` finds its exterior faces without listing every face.** `boundary_faces()`, `outward_boundary_faces()` and the checks that use them take the faces of one range of smallest nodes at a time and sort one int64 key per face, a chunk of 65,536 tetrahedra at a time; a mesh above 2,097,151 nodes no longer falls back to sorting (4T, 3) rows. `box_mesh` fills its tetrahedra in place, and the orientation, the volumes and the P1 gradients are computed by chunks. Every array is the one of before, value and dtype; `tets` stays int64. [Exterior faces on large meshes](docs/packages/galerkin/mesh3d_format.md#exterior-faces-on-large-meshes).

## 한국어

- `galerkin`: **`Mesh3D`가 모든 면을 늘어놓지 않고 외부 면을 찾습니다.** `boundary_faces()`, `outward_boundary_faces()`와 이를 쓰는 검사는 가장 작은 절점이 한 구간에 드는 면만 모아 면마다 int64 키 하나로 정렬하고, 사면체는 65,536개씩 나눠 읽습니다. 절점이 2,097,151개를 넘는 메시도 더는 (4T, 3) 행 정렬로 돌아가지 않습니다. `box_mesh`는 사면체 배열을 제자리에서 채우고, 방향·부피·P1 기울기도 청크씩 계산합니다. 모든 배열은 값과 dtype 모두 전과 같고 `tets`는 그대로 int64입니다. [큰 메시의 외부 면](packages/galerkin/mesh3d_format.md#큰-메시의-외부-면).
