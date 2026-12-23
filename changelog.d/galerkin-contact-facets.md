# Changed

## English

- `galerkin`, `simcase`: **contact names the flat facets of a hole.** The chords of a meshed hole cut into it, so a pin with clearance could overlap them. Such an overlap is reported with the depth of the facets and never refused, and a `CoarseContactWarning` says when the whole force may come from the facets: a pin that does not touch had 1.8 MN/m with 384 edges in a hole of 53. Results are unchanged. [Limits](docs/packages/galerkin/contact3d.md#limits).

## 한국어

- `galerkin`, `simcase`: **접촉이 구멍의 평평한 조각을 알립니다.** 메시로 나눈 구멍의 현은 구멍 안으로 들어오므로 틈새가 있는 핀이 현과 겹칠 수 있었습니다. 이런 겹침은 조각의 깊이와 함께 알리고 거부하지 않습니다. 힘 전체가 조각에서 나왔을 수 있으면 `CoarseContactWarning`이 알립니다. 닿지 않는 핀이 변 53개인 구멍에서 변 384개일 때 1.8 MN/m을 냈습니다. 결과는 바뀌지 않습니다. [한계](packages/galerkin/contact3d.md#한계).
