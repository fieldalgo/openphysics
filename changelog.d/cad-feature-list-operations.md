# Added

## English

- `simcase`: **the document operations of the CAD feature tree.** `workspace-cad-features.mjs` adds a sketch (on a built-in plane, a workplane or a face, with a face-attached workplane made for it) or a feature, edits a feature's parameters, moves a command and deletes a feature with its sketch. New IDs come from `next_id`, so a part drawn from a blank document has the same IDs as the acceptance fixtures. Every result is checked by the version 5 reader: a move that puts a command before what it refers to, or after the boolean that consumed its body, is refused with `CAD_FEATURE_ORDER`, and deleting a feature that a later command or a workplane still uses is refused with `CAD_FEATURE_IN_USE` and the list of those direct dependents. A unit change now also scales circle radii, the `coordinate`, `distance`, `radius` and `diameter` dimensions, hole diameters and depths and workplane offsets; angles are kept. The Studio panel that calls these operations is not part of this change. [CAD document version 5](docs/packages/simcase/cad_document_v5.md#14-implementation-notes).

## 한국어

- `simcase`: **CAD 피처 트리의 문서 작업.** `workspace-cad-features.mjs`가 스케치(기본 평면, 작업면, 또는 면 위에 두고 그 면 위 작업면을 함께 만듦)나 피처를 더하고, 피처 매개변수를 바꾸고, 명령을 옮기고, 피처를 그 스케치와 함께 지웁니다. 새 ID는 `next_id`에서 오므로 빈 문서에서 그린 부품은 인수 고정물과 같은 ID를 갖습니다. 모든 결과는 버전 5 읽기가 검사합니다. 명령을 그것이 가리키는 것보다 앞으로, 또는 그 바디를 소비한 불리언보다 뒤로 옮기면 `CAD_FEATURE_ORDER`로, 뒤의 명령이나 작업면이 아직 쓰는 피처를 지우면 `CAD_FEATURE_IN_USE`와 그 직접 의존 목록으로 거부합니다. 단위 변경은 이제 원의 반지름, `coordinate`·`distance`·`radius`·`diameter` 치수, 구멍 지름과 깊이, 작업면 오프셋도 바꾸고 각도는 그대로 둡니다. 이 작업을 부르는 Studio 패널은 이 변경에 들어 있지 않습니다. [CAD 문서 버전 5](packages/simcase/cad_document_v5.md#14-구현-메모).
