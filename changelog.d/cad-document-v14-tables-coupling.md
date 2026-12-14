# Added

## English

- `simcase`: **Studio and the CAD worker read and check the temperature tables and the coupling of CAD document version 14 alike.** In a version 14 document, `electrical_conductivity`, `young_modulus` and `thermal_expansion` may each be a table `{"kelvin": [...], "values": [...]}` of 2 to 64 points. A table that breaks the rules is refused with its first fault, in the order the contract fixes, at the property's path or at the exact list entry. A `joule` study takes `coupling` (`tolerance_k`, `iterations`, `relaxation`), and a `thermo_structural` study also takes `thermoelastic`. A coupling's faults are refused at the coupling or at the key. A sweep of a property that holds a table is refused at its parameter. The worker records the key order of these objects as written, which its JSON maps do not keep, so it refuses keys out of order as Studio does. A test reads track E's 20 grammar cases (CR1) in both readers.

## 한국어

- `simcase`: **Studio와 CAD 작업기가 CAD 문서 버전 14의 온도 표와 연성을 똑같이 읽고 검사합니다.** 버전 14 문서에서 `electrical_conductivity`, `young_modulus`, `thermal_expansion`은 각각 2–64점의 표 `{"kelvin": [...], "values": [...]}`일 수 있습니다. 규칙을 어긴 표는 계약이 정한 순서로 처음 찾은 잘못을, 속성의 경로나 정확한 목록 항목에서 거부합니다. `joule` 스터디는 `coupling`(`tolerance_k`, `iterations`, `relaxation`)을 받고, `thermo_structural` 스터디는 `thermoelastic`도 받습니다. coupling의 잘못은 coupling이나 그 키에서 거부합니다. 표를 가진 속성의 훑기는 그 매개변수에서 거부합니다. 작업기는 JSON 맵이 지키지 않는 이 객체들의 키 순서를 적힌 그대로 기록하므로, 순서가 틀린 키를 Studio처럼 거부합니다. 시험 하나가 E 갈래의 문법 사례 20개(CR1)를 두 읽개에서 읽습니다.
