# Fixed

## English

- `simcase`: **The CAD worker replays a version 15 document whose studies hold mesh settings.** Its typed read of a study refused `mesh`, `electric_mesh` and `heat_mesh` as unknown fields although its checks accepted them, so such a document could not be opened or meshed.

## 한국어

- `simcase`: **CAD 작업기가 스터디에 메시 설정이 있는 버전 15 문서를 재생합니다.** 검사는 `mesh`, `electric_mesh`, `heat_mesh`를 받았으나 스터디를 형식대로 읽는 단계가 그것을 모르는 필드로 거부해, 그런 문서를 열거나 메시할 수 없었습니다.
