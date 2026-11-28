# Added

## English

- meshloom: **the mesh faces of each input facet, interior facets included** (request R2 of the 3D geometry engine). `mesh_plc` and `generate3d` return `facet_faces`, one (F, 3) array per input facet, and `generate3d` also `facet_faces_by_tag`. A boundary face is wound outward, a face between two regions from the lower region to the higher, and a face with one region on both sides outward from its lower-numbered tetrahedron; a face on two facets is in both. The mesh and the other fields are unchanged. [meshloom kernel building blocks](docs/packages/meshloom/overview.md#kernel-building-blocks).

## 한국어

- meshloom: **입력 facet마다(내부 facet 포함) 그 위의 메시 면을 줍니다**(3D 형상 엔진의 요청 R2). `mesh_plc`와 `generate3d`는 입력 facet마다 (F, 3) 배열 하나인 `facet_faces`를 돌려주고, `generate3d`는 `facet_faces_by_tag`도 돌려줍니다. 경계 면은 바깥쪽으로, 두 영역 사이 면은 작은 번호 영역에서 큰 번호 영역 쪽으로, 양쪽이 같은 영역인 면은 번호가 작은 사면체의 바깥쪽으로 감깁니다. 두 facet에 걸친 면은 둘 다에 들어갑니다. 메시와 다른 필드는 바뀌지 않습니다. [meshloom 커널 구성 요소](packages/meshloom/overview.md#커널-구성-요소).
