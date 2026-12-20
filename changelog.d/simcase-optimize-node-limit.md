# Fixed

## English

- `simcase`: **a design point that needs too fine a mesh ends the optimization instead of running for hours.** A bound that let a slab's width fall far below the element size (5 mm tall, 1 mm elements, 1e-6 mm wide) made the mesher double the boundary vertices every round, with each round's triangulation slower than the last; `optimize` gave such a point no limit. Each design point of a region model now runs under a node limit, the spec's new `max_nodes` (default 50,000; `null` for none). Past it the point fails with `MeshLimitError`, and the search ends as `run_failed` naming the limit: the 1e-6 mm slab ends so in about a minute. The default changes no existing result: a limit does not change the meshes it allows, and the slab and cantilever optimization histories are bit-identical to those before. [Design optimization](docs/packages/simcase/optimization.md#limits).

## 한국어

- `simcase`: **너무 고운 메시가 필요한 설계점은 몇 시간 실행되는 대신 최적화를 끝냅니다.** 평판 폭이 요소 크기보다 훨씬 작아질 수 있는 범위(높이 5 mm, 요소 1 mm, 폭 1e-6 mm)에서는 메시 생성기가 라운드마다 경계 꼭짓점을 두 배로 늘리고, 라운드마다 삼각분할이 더 느려졌습니다. `optimize`는 그런 설계점에 한도를 두지 않았습니다. 이제 region 모델의 각 설계점은 절점 한도 아래에서 실행됩니다. spec의 새 키 `max_nodes`이고, 기본 50,000, `null`이면 없습니다. 한도를 넘으면 설계점은 `MeshLimitError`로 실패하고, 탐색은 한도를 밝힌 `run_failed`로 끝납니다. 1e-6 mm 평판은 약 1분 안에 그렇게 끝납니다. 기본값은 기존 결과를 바꾸지 않습니다. 한도는 허용하는 메시를 바꾸지 않으며, 평판과 외팔보의 최적화 이력이 전과 비트 단위로 같습니다. [설계 최적화](packages/simcase/optimization.md#한계).
