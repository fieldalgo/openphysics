# Added

## English

- `simcase` Studio: **the CAD worker reads a study's `acceleration_m_s2`** (CAD document version 16 section 19.1): three numbers after the study's `bodies` and before its mesh settings, on `structural` and `thermo_structural` studies of version 16 documents, refused with `CAD_SCHEMA` at `/studies/<i>/acceleration_m_s2` otherwise, checked before `bodies` as Studio's reader does. Its unit tests cover the key's place, three numbers (a boolean is not one), the kinds and version 15.

## 한국어

- `simcase` Studio: **CAD 워커가 연구의 `acceleration_m_s2`를 읽습니다**(CAD 문서 버전 16 19.1절). 버전 16 문서의 `structural`과 `thermo_structural` 연구에서 `bodies` 뒤, 메시 설정 앞에 오는 수 세 개이며, 그렇지 않으면 `/studies/<i>/acceleration_m_s2`에서 `CAD_SCHEMA`로 거부됩니다. Studio의 읽기처럼 `bodies`보다 먼저 검사합니다. 단위 시험은 키의 자리, 수 세 개(불리언은 수가 아님), 연구 종류, 버전 15를 다룹니다.
