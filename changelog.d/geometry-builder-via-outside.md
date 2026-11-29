# Fixed

## English

- A cylinder through the whole domain height whose disk lies wholly outside a domain side is refused by name (`E-3D-COMBINATION` at the feature: "is not taken yet in a 3d component …") before meshloom's builder is called. Before, card 2 with its via moved to `cx = 1.5` reached the builder, which raised `ValueError: the via must lie inside the slab`; Studio's check answered HTTP 500 and its view drew the document. On the general route of stage 5 (slice 5) such a cylinder has no part, as a box outside has none: `estimate_mesh3d`, `build_mesh3d` and the run answer as for the slab alone. [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- 도메인 높이 전체를 지나지만 원판이 도메인의 한 옆면 바깥에 완전히 놓인 원통은 meshloom builder를 부르기 전에 이름을 밝혀 거부합니다(그 피처에서 `E-3D-COMBINATION`, "is not taken yet in a 3d component …"). 전에는 비아를 `cx = 1.5`로 옮긴 카드 2가 builder에 닿아 `ValueError: the via must lie inside the slab`을 냈고, Studio 확인은 HTTP 500으로 답했으며 보기는 그 문서를 그렸습니다. 5단계 일반 경로(슬라이스 5)에서는 그런 원통에 부분이 없으며, 바깥의 상자와 같습니다: `estimate_mesh3d`, `build_mesh3d`, 실행은 판만 있을 때와 같이 답합니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#사용).
