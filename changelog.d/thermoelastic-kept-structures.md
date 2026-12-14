# Fixed

## English

- `simcase`: **a coupled thermo-elastic run keeps full structure results only at the times it records.** `solve_transient_thermoelastic3d_coupled` takes `keep`, the time indices whose stress, strain and forces are kept, and the CAD route passes the saved times and the end. Other intervals' results are dropped once the next interval starts from them. A 100-step run on 6,401 tetrahedra peaked at 205 MB instead of 411 MB, with byte-identical records.

## 한국어

- `simcase`: **연성 열탄성 실행이 기록하는 시각에서만 구조 결과 전체를 보관합니다.** `solve_transient_thermoelastic3d_coupled`는 응력, 변형률, 힘을 보관할 시각 색인 `keep`을 받고, CAD 경로는 저장 시각과 끝 시각을 넘깁니다. 다른 구간의 결과는 다음 구간이 그 결과에서 출발한 뒤 버립니다. 사면체 6,401개에서 100스텝 실행의 최대 메모리가 411 MB에서 205 MB로 줄었고, 기록은 바이트 단위로 같습니다.
