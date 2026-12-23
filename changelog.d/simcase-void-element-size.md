# Fixed

## English

- `simcase`: **an element size on a void acts on its edge.** In region documents a `mesh.controls` `element_size` on a void region, and a void feature's own `element_size`, were ignored without a word: a void has no triangles. They now give the void's edge steps of h / 2, as a region of that size beside it would, and a control on a void that no meshed region touches is refused by name. Documents with such a size get another mesh; no shipped example has one. The Turek–Hron FSI1 benchmark as a document asks for a fine cylinder this way and was solved with a 16-sided one; its drag and lift now converge. [`mesh.controls`](docs/packages/simcase/geometry_engine.md#meshcontrols).

## 한국어

- `simcase`: **빈 영역에 준 요소 크기가 그 가장자리에 걸립니다.** 영역 문서에서 `mesh.controls`가 빈 영역에 준 `element_size`와 빈 피처 자신의 `element_size`는 빈 영역에 삼각형이 없어 말없이 무시되었습니다. 이제 옆에 그 크기의 영역이 있을 때처럼 가장자리를 h / 2 간격으로 나누고, 메시하는 영역과 닿지 않는 빈 영역의 제어는 이름을 밝혀 거부합니다. 그런 크기가 있는 문서는 메시가 달라지며, 배포 예제에는 없습니다. 문서로 푸는 Turek–Hron FSI1 벤치마크는 이렇게 고운 원기둥을 요구했지만 16각형으로 풀렸고, 이제 항력과 양력이 수렴합니다. [`mesh.controls`](packages/simcase/geometry_engine.md#meshcontrols).
