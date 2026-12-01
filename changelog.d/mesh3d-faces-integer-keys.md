# Changed

## English

- `galerkin.Mesh3D.faces`, `boundary_faces`, `boundary_nodes` and `outward_boundary_faces` sort one integer key per face instead of the face rows. The arrays are the same, element for element; on a 296,041-tetrahedron mesh the face table took 0.096 s instead of 1.366 s (one machine, 2026-12-01).

## 한국어

- `galerkin.Mesh3D.faces`, `boundary_faces`, `boundary_nodes`, `outward_boundary_faces`가 면의 행 대신 면마다 정수 키 하나를 정렬합니다. 배열은 원소 하나하나까지 같으며, 사면체 296,041개 메시에서 면 표를 만드는 시간이 1.366 s에서 0.096 s로 줄었습니다(한 대의 장비, 2026-12-01).
