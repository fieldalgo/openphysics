# Added

## English

- `simcase`: **Studio reads the records of version 10 studies.** A `cad-transient-heat-v1`, `cad-electric-v1` or `cad-joule-v1` record is accepted only with exactly the fields of the contract, a version 10 document that holds its study, one value per time step or grid time, saved fields at the grid's saved times, and sums and balances that agree with their terms: each condition's heat rate or current, each interval's heat balance, the electric power against the Joule heat, and each body's generated heat. [CAD document version 10](docs/packages/simcase/cad_document_v10.md#15-implementation-notes).

## 한국어

- `simcase`: **Studio가 버전 10 스터디의 기록을 읽습니다.** `cad-transient-heat-v1`, `cad-electric-v1`, `cad-joule-v1` 기록은 계약의 필드만 정확히 갖고, 그 스터디를 담은 버전 10 문서를 품고, 시간 걸음이나 격자 시각마다 값 하나를 갖고, 격자의 저장 시각에 장을 남기고, 합과 균형이 그 항과 맞을 때만 받아들입니다. 조건마다 열량이나 전류, 구간마다 열 균형, 전력과 줄 열, 바디마다 발생 열을 봅니다. [CAD 문서 버전 10](packages/simcase/cad_document_v10.md#15-구현-노트).
