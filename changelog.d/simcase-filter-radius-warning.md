# Added

## English

- `simcase`: **`mechanics.topology2d` and `mechanics.topology3d` warn when `filter_radius` reaches almost no neighbouring element** (`W-FILTER-RADIUS`: on average fewer than 3 other triangles, or one other tetrahedron). The filter then does little or nothing and the design depends on the mesh. No design changes. [Filter radius](docs/packages/simcase/mechanics_topology2d.md).

## 한국어

- `simcase`: **`mechanics.topology2d`와 `mechanics.topology3d`가 `filter_radius`가 이웃 요소에 거의 닿지 않으면 경고합니다**(`W-FILTER-RADIUS`: 다른 삼각형이 평균 3개, 사면체는 1개보다 적을 때). 그때 필터는 거의 일하지 않고 설계가 메시에 따라 달라집니다. 설계는 바뀌지 않습니다. [필터 반지름](packages/simcase/mechanics_topology2d.md).
