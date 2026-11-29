# Added

## English

- `simcase`: **`I-THIN-LAYER` names a 3D region with fewer than two elements through its thickness.** Thickness is the smallest extent of the region's axis-aligned bounding box. On the meshloom route the elements through it are the thickness over the median tetrahedron extent along that axis; on the extrude route they are the exact sub-layer count. Studio card 1 at 40, 20 and 10 µm puts about one tetrahedron layer through its 10 µm oxide, where the Tmax rise is 4–9 % low against an independent reference; it is now named there, and not once the oxide and via are controlled to 3.4 µm. No mesh changes. A region thin only in part, or along a direction that is not an axis, is not detected. [3D boxes and slab layers](docs/packages/simcase/geometry_engine3d.md#limits).

## 한국어

- `simcase`: **두께 방향 요소가 둘보다 적은 3D 영역을 `I-THIN-LAYER`로 알립니다.** 두께는 영역의 축 정렬 경계 상자의 가장 작은 폭입니다. 두께 방향 요소 수는 meshloom 경로에서는 두께를 그 축 방향 사면체 폭의 중앙값으로 나눈 값이고, 압출 경로에서는 정확한 하위 층 수입니다. Studio 카드 1은 40, 20, 10 µm에서 10 µm 산화막을 사면체 약 한 층으로 지나며, 이때 Tmax 상승이 독립 참조보다 4–9 % 낮습니다. 이제 그 경우를 알리고, 산화막과 비아를 3.4 µm로 제어하면 알리지 않습니다. 메시는 바뀌지 않습니다. 일부만 얇거나 축이 아닌 방향으로 얇은 영역은 찾지 못합니다. [3D 상자와 판 층](packages/simcase/geometry_engine3d.md#한계).
