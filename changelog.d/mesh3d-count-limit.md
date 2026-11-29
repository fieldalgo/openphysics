# Fixed

## English

- `simcase`: **a 3D mesh larger than `mesh.element_count_limit` is refused after meshing.** The limit was checked only against the estimate before meshing. meshloom's `max_points` cap counts points, not tetrahedra, so an estimate that under-counted let a larger mesh through: Studio card 1 with the oxide and via controlled to 1.7 µm was estimated at 516,431 tetrahedra and built with 734,088 under the 600,000 limit. On the meshloom and builder routes, `build_mesh3d` now checks the tetrahedra built and refuses a larger mesh with `E-MESH-COUNT`, giving the count, the limit and the estimate. Nothing is returned or solved, and Studio's mesh job and 3D heat run end with the same words. A count equal to the limit is taken; the extrude route already checked its exact count before extruding. [3D boxes and slab layers](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- `simcase`: **`mesh.element_count_limit`보다 큰 3D 메시를 메시한 뒤 거부합니다.** 지금까지 한도는 메시하기 전에 추정값에만 대어 보았습니다. meshloom의 `max_points` 상한은 사면체가 아닌 점을 세므로, 추정이 모자라면 더 큰 메시가 통과했습니다. 산화막과 비아를 1.7 µm로 제어한 Studio 카드 1은 추정 516,431개였지만 600,000 한도 아래에서 734,088개로 만들어졌습니다. 이제 meshloom과 builder 경로에서 `build_mesh3d`가 만든 사면체 수를 확인하고, 더 큰 메시를 `E-MESH-COUNT`로 거부하며 사면체 수, 한도, 추정값을 알립니다. 아무것도 돌려주거나 풀지 않으며, Studio의 메시 작업과 3D 열 실행도 같은 문구로 끝납니다. 한도와 같은 수는 받습니다. 압출 경로는 이미 압출 전에 정확한 수를 확인했습니다. [3D 상자와 판 층](packages/simcase/geometry_engine3d.md#사용).
