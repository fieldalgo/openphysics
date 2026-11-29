# Added

## English

- `simcase`: `I-MESH-GRADING-CAPPED` (info, at `mesh.controls[i]`) says when a `3d` distance grading asks the size to rise faster than the distance from the selection (`far` − `near` more than `refinement_distance`): it is meshed as if `refinement_distance` were `far` − `near`, and the message gives that distance. `build_mesh3d` and `estimate_mesh3d` both carry it; the document written with that distance gives the bit-identical mesh and no note. [Distance grading](docs/packages/simcase/geometry_engine3d.md#distance-grading).

## 한국어

- `simcase`: `3d` 거리 등급이 크기를 선택으로부터의 거리보다 빠르게 키우도록 요청하면(`far` − `near`가 `refinement_distance`보다 큼) `I-MESH-GRADING-CAPPED`(정보, `mesh.controls[i]`)로 알립니다. `refinement_distance`가 `far` − `near`인 것처럼 메시하며, 문구가 그 거리를 알려 줍니다. `build_mesh3d`와 `estimate_mesh3d` 모두에 실립니다. 그 거리로 쓴 문서는 비트 단위로 같은 메시를 주고 알림은 없습니다. [거리 등급](packages/simcase/geometry_engine3d.md#거리-등급).
