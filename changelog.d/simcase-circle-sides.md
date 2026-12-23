# Added

## English

- `simcase`: **a circle with the fewest sides says so.** A document meshed from geometry regions gives a circle at least 16 sides, and no more until `mesh.element_size` is below 0.74 of its radius, so halving the size above that does not refine a small hole: its peak stress moves by 1 % while it is 14 % too low. `I-CIRCLE-SIDES` now reports each such circle once, with the size below which it gets more sides, and points to `circle_segment_count` and `near`. Information only; no mesh changes. [The meshine hand-off](docs/packages/simcase/geometry_engine.md#the-meshine-hand-off).

## 한국어

- `simcase`: **변이 가장 적은 원을 알려 줍니다.** 기하 영역에서 메시하는 문서는 원에 변을 16개 이상 주고, `mesh.element_size`가 반지름의 0.74배보다 작아질 때까지 늘리지 않습니다. 그래서 그보다 큰 크기를 반으로 줄여도 작은 구멍은 고와지지 않아, 최대 응력이 1 % 움직이지만 14 % 낮습니다. 이제 `I-CIRCLE-SIDES`가 그런 원마다 한 번, 변이 늘기 시작하는 크기와 함께 알리고 `circle_segment_count`와 `near`를 안내합니다. 정보일 뿐이며 메시는 바뀌지 않습니다. [meshine 넘기기](packages/simcase/geometry_engine.md#meshine-넘기기).
