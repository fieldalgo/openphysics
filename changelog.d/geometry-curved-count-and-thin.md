# Fixed

## English

- With general cylinders and spheres, `build_mesh3d` now checks the built mesh against `mesh.element_count_limit` and refuses a larger one with `E-MESH-COUNT`, as it does for prisms. It also names each region with fewer than two elements through its thickness (`I-THIN-LAYER`), with the same rule and words as for prisms. Before, such a component returned a mesh over the limit and never reported a thin layer. [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- 일반 원통과 구가 있을 때 `build_mesh3d`가 만든 메시를 `mesh.element_count_limit`와 비교하고, 프리즘과 같이 더 큰 메시를 `E-MESH-COUNT`로 거부합니다. 두께 방향 요소가 둘보다 적은 영역도 프리즘과 같은 규칙과 말로 알립니다(`I-THIN-LAYER`). 전에는 그런 구성 요소가 한도를 넘는 메시를 돌려주었고, 얇은 층을 알리지 않았습니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#사용).
