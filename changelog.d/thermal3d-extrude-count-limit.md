# Fixed

## English

- `simcase`: **`run()` of `thermal.steady3d`, `thermal.transient3d` and `joule.steady3d` applies `mesh.element_count_limit` on the extrude route.** For a component holding one slab `layers` feature, `run()` extruded and solved whatever the mesh's size, while `build_thermal3d_mesh` refused the same document; a 0.1 mm element size with a limit of 1000 built 2,457,600 tetrahedra and ran until memory ran out. The exact count is now checked after the footprint mesh and before extruding, with the refusal `build_thermal3d_mesh` gives (`E-MESH-ESTIMATE` at `mesh.element_count_limit`). A document on that route above its limit, the default of 600,000 included, that ran before is now refused; raise `mesh.element_count_limit` or use a larger `mesh.element_size`. No test, shipped example or Studio template exceeds it. Studio's 3D run always meshed through its mesh job, which applied the limit. [3D steady heat](docs/packages/simcase/thermal_steady3d.md#keys).

## 한국어

- `simcase`: **`thermal.steady3d`, `thermal.transient3d`, `joule.steady3d`의 `run()`이 압출 경로에서 `mesh.element_count_limit`을 지킵니다.** 슬래브 `layers` 피처 하나만 있는 구성 요소에서 `run()`은 메시 크기와 상관없이 압출하고 풀었고, 같은 문서를 `build_thermal3d_mesh`는 거부했습니다. 요소 크기 0.1 mm에 한도 1000이면 사면체 2,457,600개를 만들고 메모리가 바닥날 때까지 돌았습니다. 이제 바닥 메시 뒤, 압출 전에 정확한 개수를 검사하며 `build_thermal3d_mesh`와 같은 거부(`mesh.element_count_limit`의 `E-MESH-ESTIMATE`)를 냅니다. 그 경로에서 한도(기본 600,000 포함)를 넘으면서 전에 돌던 문서는 이제 거부됩니다. `mesh.element_count_limit`을 올리거나 더 큰 `mesh.element_size`를 쓰십시오. 시험, 함께 배포하는 예제, Studio 서식 가운데 넘는 것은 없습니다. Studio의 3D 실행은 늘 한도를 지키는 메시 작업을 거쳤습니다. [3D 정상 열](packages/simcase/thermal_steady3d.md#키).
