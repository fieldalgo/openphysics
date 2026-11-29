# Added

## English

- meshloom: **a graded size together with sizes per region** (request R4 of the 3D geometry engine). `generate3d(..., h=..., h_field=f)` and `mesh_plc` take `h_field`, a size function like a graded `h`, with `h` as one number or a mapping from region name to size: the size at a point is the smaller of its region's `h` and `h_field` there, so a field can refine near a small feature inside regions that keep their own sizes. The point cap's default uses the smaller size. `h_field` is refused when `h` is itself a function. Calls without `h_field` mesh exactly as before. [meshloom graded sizes](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **단계적 크기를 영역별 크기와 함께 씁니다**(3D 형상 엔진의 요청 R4). `generate3d(..., h=..., h_field=f)`와 `mesh_plc`는 `h_field`를 받습니다. `h_field`는 단계적 `h`와 같은 크기 함수이고, `h`는 숫자 하나나 영역 이름별 크기 매핑입니다. 한 점의 크기는 그 영역의 `h`와 그곳의 `h_field` 중 작은 값이므로, 영역마다 제 크기를 지키면서 작은 특징 근처만 함수로 세분화할 수 있습니다. 점 상한의 기본값은 작은 크기로 계산합니다. `h`가 이미 함수이면 `h_field`는 거부합니다. `h_field` 없는 호출은 전과 똑같이 메시가 됩니다. [meshloom 단계적 크기](packages/meshloom/overview.md).
