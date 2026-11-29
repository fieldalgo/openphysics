# Fixed

## English

- `simcase`: **the 3D rounding refusal names the two parts that hold the values** (stage 5, slice 2). Two extrudes whose close vertices lie on the domain's y0 edge were refused as "domain.y0 and domain.y0 round to the same coordinate …" at the domain, naming one part twice, a part that does not hold the values, and no feature; the refusal now reads "west.right and east.left round to the same coordinate …" at the later extrude, as off the edge. [What it refuses](docs/packages/simcase/geometry_engine3d.md#what-it-refuses).

## 한국어

- `simcase`: **3D 반올림 거부가 값을 지니는 두 부분을 이름 붙임**(5단계 슬라이스 2). 가까운 꼭짓점이 도메인의 y0 변에 놓인 두 압출은 "domain.y0 and domain.y0 round to the same coordinate …"로 도메인에서 거부되어, 한 부분을 두 번, 그 값을 지니지 않는 부분을, 피처 없이 적었습니다. 이제 변에서 떨어진 경우처럼 나중 압출에서 "west.right and east.left round to the same coordinate …"로 거부합니다. [거부하는 것](packages/simcase/geometry_engine3d.md#거부하는-것).
