# Added

## English

- CAD worker (CAD document version 16): a part document's `repair`, `defeature`, `enclosure` and `cavity` commands (sections 5.1, 5.2, 6.1 and 6.2) are read with their keys and types and refused by name at replay (`CAD_WORKER` at `/commands/<i>`, `params` `{"reason": "not_implemented", "op"}`) until each feature is implemented; a version 15 document holding them is refused as an unknown command, as before. Studio does not read them yet.

## 한국어

- CAD 워커(CAD 문서 버전 16): 부품 문서의 `repair`, `defeature`, `enclosure`, `cavity` 명령(5.1, 5.2, 6.1, 6.2절)을 키와 형식대로 읽고, 각 기능이 구현될 때까지 재생에서 이름을 밝혀 거부합니다(`/commands/<i>`의 `CAD_WORKER`, `params` `{"reason": "not_implemented", "op"}`). 이 명령을 담은 버전 15 문서는 이전처럼 알 수 없는 명령으로 거부됩니다. Studio는 아직 이 명령을 읽지 않습니다.
