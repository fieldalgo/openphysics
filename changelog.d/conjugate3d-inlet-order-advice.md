# Fixed

## English

- `simcase`: **the warning of a 3D conjugate heat inlet that loses flow says what to do.** `W-PRESCRIBED-FLOW` of `thermal.conjugate3d` only advised a finer mesh; with one element across the duct it can also be written before the walls in `flow.prescribed_velocity`, where the walls are parallel to it, and then loses nothing. [Page](docs/packages/simcase/conjugate_heat.md).

## 한국어

- `simcase`: **유량을 잃는 3D 복합 열전달 입구의 경고가 할 일을 알려 줍니다.** `thermal.conjugate3d`의 `W-PRESCRIBED-FLOW`는 메시를 잘게 하라고만 했습니다. 덕트를 요소 하나가 가로지를 때에도, 벽이 입구 속도와 나란하면 `flow.prescribed_velocity`에서 입구를 벽보다 먼저 써서 유량을 잃지 않을 수 있습니다. [문서](packages/simcase/conjugate_heat.md).
