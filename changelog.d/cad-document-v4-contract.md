# Added

## English

- Docs: **the planned CAD document version 4 contract**. It specifies document-wide IDs that are never reused (`next_id`), the `mm`/`cm`/`m`/`in` units and how a unit change keeps the geometry, workplanes (the worker still builds XY only), fixed-temperature conditions over face sets with `unresolved` items, the transfer rule that keeps a condition on a face only when its successor is unique and covers only chosen faces, one undo entry per user action, stable refusal codes, upgrades from versions 1–3, and which files each implementation track owns. Studio does not read or write version 4 yet. [CAD document version 4](docs/packages/simcase/cad_document_v4.md).

## 한국어

- 문서: **계획된 CAD 문서 버전 4 계약**을 적었습니다. 다시 쓰지 않는 문서 전체 ID(`next_id`), `mm`/`cm`/`m`/`in` 단위와 단위를 바꿔도 형상을 유지하는 방법, 작업면(작업기는 여전히 XY만 만듦), `unresolved` 항목을 가진 면 집합 위의 고정 온도 조건, 후속 면이 유일하고 고른 면만 덮을 때에만 조건을 유지하는 이전 규칙, 사용자 동작마다 실행 취소 항목 하나, 고정된 거부 코드, 버전 1–3에서 올리기, 구현 갈래별로 맡는 파일을 정합니다. Studio는 아직 버전 4를 읽거나 쓰지 않습니다. [CAD 문서 버전 4](packages/simcase/cad_document_v4.md).
