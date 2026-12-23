# Added

## English

- `simcase` Studio: **the refusals of a study that lists its bodies** (version 16 section 18.4), before meshing. A structural condition with faces on listed and on left-out bodies is refused with `CAD_STUDY_BODIES` `{"reason": "condition", "condition", "face", "body"}`. A heat coupled back to the structure is refused with `{"reason": "coupled"}`. A structural condition wholly on left-out bodies takes no part in the study and is not refused; the check keeps its id for the record.

## 한국어

- `simcase` Studio: **바디를 나열한 연구의 거부**(버전 16 18.4절)를 메시 전에 합니다. 나열한 바디와 빠진 바디 모두에 면이 있는 구조 조건은 `CAD_STUDY_BODIES` `{"reason": "condition", "condition", "face", "body"}`로 거부됩니다. 구조로 되돌아가 결합된 열은 `{"reason": "coupled"}`로 거부됩니다. 빠진 바디에만 있는 구조 조건은 연구에 들지 않고 거부되지도 않으며, 점검은 기록을 위해 그 ID를 남깁니다.
