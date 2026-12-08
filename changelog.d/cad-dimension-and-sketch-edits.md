# Added

## English

- `simcase`: **CAD version 5 dimension and sketch edits as document operations.** `editDimensions` writes one Apply of any dimension kind of version 5 (length, coordinate, distance, radius, diameter, angle), keyed by sketch and constraint and checked against its bounds. `editSketch` moves a sketch to another plane or workplane and adds or removes its points, curves and constraints in one operation, and `addWorkplane` adds an explicit or face-attached workplane. The Studio panel that calls them is not part of this change. [CAD document version 5](docs/packages/simcase/cad_document_v5.md#14-implementation-notes).

## 한국어

- `simcase`: **CAD 버전 5 치수·스케치 편집을 문서 작업으로.** `editDimensions`는 버전 5의 모든 치수 종류(length, coordinate, distance, radius, diameter, angle)를 스케치와 구속 키로 한 번의 적용에 쓰고 범위를 검사합니다. `editSketch`는 스케치를 다른 평면이나 작업면으로 옮기고 점, 곡선, 구속을 한 작업으로 더하거나 지우며, `addWorkplane`은 명시 작업면이나 면 위 작업면을 더합니다. 이를 부르는 Studio 패널은 이 변경에 들어 있지 않습니다. [CAD 문서 버전 5](packages/simcase/cad_document_v5.md#14-구현-메모).
