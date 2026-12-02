# Changed

## English

- `simcase`: **3D meshing refuses covered face strips before meshloom when they alone would exceed `mesh.element_count_limit`.** Where a feature's face ends inside a coplanar face of a later feature (two boxes overlapping by a small offset, say), the provenance contract keeps the covered part a separate face as wide as the offset, and meshloom has to mesh it at that width: two boxes sharing a face with a 1e-3 mm overlap meshed for 254 s and were then refused with `E-MESH-COUNT`. Such strips cost about 60 tetrahedra per length / width (60.6 to 77.9 measured on 13 face-overlap documents); when their sum is over the limit, `build_mesh3d` and the estimate refuse at once with `E-MESH-ESTIMATE` at the later feature, naming both features, the strips' width and length, and the estimate. Strips under the limit are meshed as before. Studio's builder check shows these words and suggests no element size. [3D geometry engine](docs/packages/simcase/geometry_engine3d.md#what-it-refuses).

## 한국어

- `simcase`: **3D 메시는 덮인 면 띠만으로 `mesh.element_count_limit`를 넘으면 meshloom에 넘기기 전에 거부합니다.** 피처의 면이 같은 평면에 놓인 나중 피처의 면 안에서 끝나면(작은 차이로 겹친 두 상자 등), 출처 계약이 덮인 부분을 그 차이만큼 좁은 별도 면으로 남기고, meshloom은 그 폭으로 메시해야 합니다. 1e-3 mm 겹쳐 면을 공유하는 두 상자는 254 s 동안 메시된 뒤 `E-MESH-COUNT`로 거부됐습니다. 이런 띠는 길이 / 폭당 사면체 약 60개가 들고(면 겹침 문서 13개에서 60.6–77.9 측정), 그 합이 한도를 넘으면 `build_mesh3d`와 추정이 나중 피처에서 `E-MESH-ESTIMATE`로 바로 거부하며, 두 피처와 띠의 폭·길이와 추정을 밝힙니다. 한도 아래의 띠는 전처럼 메시합니다. Studio의 builder 검사는 이 문구를 보여 주고 요소 크기를 제안하지 않습니다. [3D 형상 엔진](packages/simcase/geometry_engine3d.md#거부하는-것).
