# Added

## English

- `meshloom`: **`meshloom.triangulate_facet(points, loops)` is public.** It triangulates one planar facet with holes (outer loop first, even-odd) exactly as `generate3d` triangulates every facet, and returns the named tuple `FacetTriangulation(triangles, axis)`, which still unpacks as `tris, axis`. Refusals are typed: `InvalidPLC` with a witness (`{"type": 2 or 3, "facet": 0}`, or `{"type": 1, "vertex": i}` for a coordinate outside the kernel's range), and a plain `ValueError` for malformed input; messages are unchanged. On 180 facet inputs the public call, the private `meshloom._core.triangulate_facet` and the previous release give byte-identical triangles and identical messages, and `generate3d` output is unchanged. [meshloom overview](docs/packages/meshloom/overview.md#facet-triangulation).

## 한국어

- `meshloom`: **`meshloom.triangulate_facet(points, loops)`를 공개합니다.** 구멍이 있는 평면 면 하나(바깥 고리가 먼저, 짝홀 규칙)를 `generate3d`가 각 면을 삼각 분할하는 방식 그대로 삼각 분할하고, named tuple `FacetTriangulation(triangles, axis)`를 돌려줍니다. 지금처럼 `tris, axis`로 풀 수 있습니다. 거절은 타입이 있습니다. 증인이 붙은 `InvalidPLC`(`{"type": 2 또는 3, "facet": 0}`, 커널 범위 밖 좌표는 `{"type": 1, "vertex": i}`)이고, 형식이 잘못된 입력은 순수 `ValueError`입니다. 메시지는 그대로입니다. 면 입력 180개에서 공개 호출, 비공개 `meshloom._core.triangulate_facet`, 이전 릴리스가 바이트까지 같은 삼각형과 같은 메시지를 내고, `generate3d` 출력도 그대로입니다. [meshloom 개요](packages/meshloom/overview.md#면-삼각-분할).
