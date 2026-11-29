# Fixed

## English

- `build_mesh3d` refuses a trapezoid or polygon extrude beside a cylinder or sphere outside meshloom's builder shapes by name (`E-3D-COMBINATION` at the extrude), where it crashed or ended in a meshloom error; rect extrudes stay taken. [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#limits).
- A cylinder crossing a rect extrude beside general curved shapes is refused naming the extrude's side by slice 2's names (`left`, `right`, `y0`, `y1`), not a box's (`x0`, `x1`). [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#general-cylinders-and-spheres-slice-5).

## 한국어

- `build_mesh3d`가 meshloom builder 모양이 아닌 원통이나 구 곁의 사다리꼴·다각형 압출을, 충돌하거나 meshloom 오류로 끝나던 대신 이름을 밝혀 거부합니다(압출에서 `E-3D-COMBINATION`). 사각형 압출은 그대로 받습니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#한계).
- 일반 곡면 곁의 사각형 압출을 가로지르는 원통을 거부할 때, 상자의 이름(`x0`, `x1`)이 아니라 슬라이스 2의 옆면 이름(`left`, `right`, `y0`, `y1`)으로 압출의 옆면을 댑니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#일반-원통과-구슬라이스-5).
