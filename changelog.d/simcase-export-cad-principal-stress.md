# Added

## English

- simcase: `export.export_cad_record` and `export_cad_time_series` also write a structural record's principal stresses as the cell data `principal_stress_1`, `principal_stress_2` and `principal_stress_3` (Pa, in decreasing order). Their unit is the registry's `stress`, as for the 2D export's `stress_xx`, and the FieldData `conventions` states the order.

## 한국어

- simcase: `export.export_cad_record`와 `export_cad_time_series`가 구조 기록의 주응력도 cell data `principal_stress_1`, `principal_stress_2`, `principal_stress_3`(Pa, 큰 것부터)로 씁니다. 단위는 2D 내보내기의 `stress_xx`처럼 등록부의 `stress`를 따르고, FieldData `conventions`가 순서를 밝힙니다.
