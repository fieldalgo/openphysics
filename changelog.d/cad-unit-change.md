# Added

## English

- `simcase`: **a CAD document's length unit can be changed without moving its geometry.** **Length unit** in the CAD inspector rewrites every stored length (sketch coordinates, length constraints, extrusion depths, workplane origins) in `mm`, `cm`, `m` or `in` by the exact factor ratio, as one undo step. Converting to any unit and back reproduces every replayed vertex, face area and the volume within a relative 10⁻¹², and every condition stays on its face (acceptance case N2). [CAD document version 4](docs/packages/simcase/cad_document_v4.md#11-implementation-notes).

## 한국어

- `simcase`: **CAD 문서의 길이 단위를 형상을 움직이지 않고 바꿀 수 있습니다.** CAD 검사 창의 **길이 단위**는 저장된 모든 길이(스케치 좌표, 길이 구속, 돌출 깊이, 작업면 원점)를 정확한 계수 비로 `mm`, `cm`, `m`, `in`으로 다시 쓰며, 실행 취소 한 단계입니다. 어느 단위로 갔다가 돌아와도 재생한 모든 꼭짓점, 면 넓이, 부피가 상대 10⁻¹² 안에서 같고, 모든 조건이 자기 면에 남습니다(수용 사례 N2). [CAD 문서 버전 4](packages/simcase/cad_document_v4.md#11-구현-메모).
