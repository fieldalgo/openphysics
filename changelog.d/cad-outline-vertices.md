# Added

## English

- `simcase`: **CAD outlines gain and lose vertices.** **Outline vertices** in the CAD inspector adds a vertex at a side's midpoint, which keeps the shape, or removes the corner at a side's end, which joins two sides. New points and sides take IDs from `next_id`. The constraints keep the sketch fully constrained, and conditions on the changed sides follow the version 4 transfer rule in the same undo step. The worker's replay reply now lists the solved sketch points by ID (`points_mm`). Acceptance case T11 (deleting a line asks as a merge, with the survivor as the only candidate) is wired. [CAD document version 4](docs/packages/simcase/cad_document_v4.md#11-implementation-notes).

## 한국어

- `simcase`: **CAD 윤곽에 꼭짓점을 넣고 뺄 수 있습니다.** CAD 검사 창의 **윤곽 꼭짓점**은 옆면의 중점에 꼭짓점을 넣거나(모양 유지), 옆면 끝의 모서리를 빼서 두 옆면을 잇습니다. 새 점과 옆면은 `next_id`에서 ID를 받습니다. 구속은 스케치를 완전히 구속된 상태로 유지하고, 바뀐 옆면의 조건은 같은 실행 취소 단계에서 버전 4 이전 규칙을 따릅니다. worker의 재생 응답이 이제 ID별 풀린 스케치 점(`points_mm`)을 줍니다. 수용 사례 T11(선 삭제는 남은 옆면만 후보로 하는 병합으로 물음)을 연결했습니다. [CAD 문서 버전 4](packages/simcase/cad_document_v4.md#11-구현-메모).
