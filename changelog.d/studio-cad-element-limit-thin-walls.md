# Fixed

## English

- `simcase` Studio: **thin walls no longer read "a larger mesh size changes little".** `CAD_MESH_LIMIT` `elements` and `unknowns` now carry `graded_share`, the curved surfaces' share of the count, counted in full even where the count stops. Studio says that a larger size changes little, and that a larger curve tolerance helps, only where that share is at least 0.2 (`TOLERANCE_SHARE`). Below it, thin walls or local sizes set the count and the refusal says to use a larger size. Before, the elements and unknowns refusals said a larger size changes little for any count twice its volume term. That was wrong for a flat 600 × 600 × 1 mm plate at 3 mm, which no tolerance changes and which fits at 6 mm. [CAD document version 16 section 21](docs/packages/simcase/cad_document_v16.md#21-the-counts-in-the-element-limit-refusal), [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio: **얇은 벽에 "메시 크기를 키워도 거의 바뀌지 않는다"고 하지 않습니다.** `CAD_MESH_LIMIT` `elements`와 `unknowns`는 이제 셈에서 곡면이 차지하는 몫 `graded_share`를 싣고, 셈이 멈춰도 그 몫은 끝까지 셉니다. Studio는 그 몫이 0.2(`TOLERANCE_SHARE`) 이상일 때만 크기를 키워도 거의 바뀌지 않고 곡선 허용오차를 키우면 줄어든다고 말합니다. 그보다 작으면 얇은 벽이나 국소 크기가 셈을 정하므로 크기를 키우라고 말합니다. 전에는 elements와 unknowns 거부가 부피 항의 두 배인 셈마다 크기를 키워도 거의 바뀌지 않는다고 했습니다. 평평한 600 × 600 × 1 mm 판은 3 mm에서 어떤 허용오차로도 바뀌지 않고 6 mm에서 들어가므로 틀린 말이었습니다. [CAD 문서 버전 16 21절](packages/simcase/cad_document_v16.md#21-요소-한도-거부의-수), [작업 공간](packages/simcase/workspace.md).
