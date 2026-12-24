# Added

## English

- `simcase` Studio: **coupled heat and structure on a study's listed bodies** (version 16 section 18.4). On one mesh the heat runs on every body and the structure on the listed ones at the same nodes. With `coupling.thermoelastic` only the listed bodies take the thermoelastic heat and the heat capacity at constant strain; a left-out body takes neither and keeps its heat capacity as given, and the check that the capacity at constant strain is positive reads the listed bodies only. A coupled Joule loop (conductivity given as a table) under a heat-structure study gives the listed bodies the whole model's temperature, since the loop does not read the structure.

## 한국어

- `simcase` Studio: **연구가 나열한 바디에서 열과 구조의 연성**(버전 16 18.4절). 한 메시에서 열은 모든 바디에서 풀고, 구조는 나열한 바디에서 같은 절점으로 풉니다. `coupling.thermoelastic`이 있으면 나열한 바디만 열탄성 열과 일정 변형률 열용량을 받으며, 빠진 바디는 둘 다 받지 않고 주어진 열용량을 그대로 쓰며, 일정 변형률 열용량이 양수인지의 점검은 나열한 바디만 읽습니다. 열-구조 연구 아래의 연성 줄 루프(전기 전도도가 표로 주어짐)는 구조를 읽지 않으므로, 나열한 바디에 모델 전체의 온도를 줍니다.
