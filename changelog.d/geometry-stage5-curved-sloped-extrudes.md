# Fixed

## English

- `build_mesh3d` refuses a trapezoid or polygon extrude beside a cylinder or sphere outside meshloom's builder shapes by name (`E-3D-COMBINATION` at the extrude), where it crashed or ended in a meshloom error; rect extrudes stay taken, and a cylinder crossing one names its side as slice 2 does (`left`, `right`, `y0`, `y1`). [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#limits).

## 한국어

- `build_mesh3d`가 meshloom builder 모양이 아닌 원통이나 구 곁의 사다리꼴·다각형 압출을, 충돌하거나 meshloom 오류로 끝나던 대신 이름을 밝혀 거부합니다(압출에서 `E-3D-COMBINATION`). 사각형 압출은 그대로 받으며, 이를 가로지르는 원통은 슬라이스 2처럼 옆면 이름(`left`, `right`, `y0`, `y1`)을 댑니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#한계).
