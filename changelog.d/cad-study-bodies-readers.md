# Added

## English

- simcase: **the CAD readers take a study's `bodies`** (CAD document version 16 section 18.1). Studio's reader and the CAD worker's reader accept the key on a `structural` or `thermo_structural` study, after its element order and shape and before its mesh settings. They refuse it, with the same code and path, on another kind, in a version 15 document, out of place, empty, not a list, or with an entry that is not a string, repeats an earlier one or names no body of the model. In an assembly the entries are `<instance>:<body>`. Studio's study edits write the key in its place and keep it across a change between the structural kinds. Nothing solves with it yet.

## 한국어

- simcase: **CAD 읽기가 연구의 `bodies`를 받습니다**(CAD 문서 버전 16 18.1절). Studio의 읽기와 CAD 작업기의 읽기는 이 키를 `structural`이나 `thermo_structural` 연구의 요소 차수와 모양 뒤, 메시 설정 앞에서 받습니다. 다른 종류, 버전 15 문서, 틀린 자리, 빈 목록, 목록이 아닌 값, 문자열이 아니거나 앞 항목을 되풀이하거나 모델의 어떤 바디도 지정하지 않는 항목은 같은 코드와 경로로 거부합니다. 어셈블리에서 항목은 `<instance>:<body>`입니다. Studio의 연구 편집은 키를 제자리에 쓰고 구조 종류 사이를 바꿀 때 지킵니다. 아직 이 키로 푸는 것은 없습니다.
