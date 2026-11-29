# Added

## English

- `meshine`, `galerkin`: **Circle boundaries travel with the mesh.** `meshine.TriMesh.boundary_curves` records, as metadata, `{name: ((cx, cy), radius)}` for each boundary name that lies wholly on one input `Circle`; nodes and triangles are unchanged. `galerkin.from_mesher` carries it into the new optional `Mesh.boundary_curves`. Curved P2 electrostatics takes it with `curved_edges="from-mesh"`, giving the doubles of the same circles given by hand. A mesh without it is refused for `"from-mesh"` and otherwise behaves as before. Arcs (parts of loops) are not described. [P2 electrostatics](docs/packages/galerkin/electrostatics_p2.md#curved-edges).

## 한국어

- `meshine`, `galerkin`: **원 경계 정보가 메시와 함께 전달됩니다.** `meshine.TriMesh.boundary_curves`는 입력 `Circle` 하나 위에 통째로 놓인 경계 이름마다 `{이름: ((cx, cy), 반지름)}`을 메타데이터로 기록하며, 절점과 삼각형은 바뀌지 않습니다. `galerkin.from_mesher`가 이를 새 선택 속성 `Mesh.boundary_curves`로 넘깁니다. 곡선 P2 정전기는 `curved_edges="from-mesh"`로 이를 받아, 같은 원을 손으로 준 경우와 같은 수치를 냅니다. 이 정보가 없는 메시는 `"from-mesh"`에서 거부되고, 그 밖에는 전과 같이 동작합니다. 호(고리의 일부)는 기술하지 않습니다. [P2 정전기](packages/galerkin/electrostatics_p2.md#곡선-변).
