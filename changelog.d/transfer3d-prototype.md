# Added

## English

- `galerkin`: **a prototype of field transfer between two tetrahedral meshes (CAD stage 7d).** The internal module `galerkin.coupling.transfer3d` locates points in a source mesh through a uniform grid of tetrahedron bounding boxes. On a shared face or edge it takes the deepest holder, with depths within 1e-12 counting as equal, then the lowest index. It interpolates nodal P1 fields, which reproduces linear fields to rounding. It projects nodal or element fields onto the target's P1 space conservatively: the projection keeps the integral that its quadrature on the target gives. It gives each point's exact distance to the source boundary. A target point outside the source is refused, naming it with its distance, unless it lies within a stated distance, in which case it is evaluated at its nearest boundary point. Not yet part of the public API.

## 한국어

- `galerkin`: **두 사면체 메시 사이 필드 전달의 시제품(CAD 7d단계).** 내부 모듈 `galerkin.coupling.transfer3d`는 사면체 경계 상자의 균일 격자로 원본 메시에서 점을 찾습니다. 공유된 면이나 모서리 위의 점은 가장 깊이 담는 사면체를 고르되 1e-12 안의 깊이는 같은 것으로 보고, 같으면 가장 낮은 번호를 고릅니다. 절점 P1 필드를 보간하며 선형 필드를 반올림 오차까지 재현합니다. 절점 또는 요소 필드를 대상 메시의 P1 공간에 보존적으로 투영합니다. 투영은 대상 메시 위 적분 규칙이 주는 적분을 유지합니다. 점마다 원본 경계까지의 정확한 거리를 줍니다. 원본 밖의 대상 점은 거리와 함께 이름을 적어 거부하되, 정한 거리 안이면 가장 가까운 경계 점에서 값을 구합니다. 아직 공개 API가 아닙니다.
