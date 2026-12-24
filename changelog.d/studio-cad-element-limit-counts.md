# Changed

## English

- `simcase` Studio: **the element-limit refusal says why.** `CAD_MESH_LIMIT` `elements` keeps its code and keys and adds `tetrahedra`, `volume_tetrahedra`, `whole` (false when the count stopped once it passed the limit), and the run's `h_mm` and `curve_tolerance_mm`. Studio says "at least" for a count that stopped. When small features set the mesh, it says that a larger curve tolerance helps, with twice the present one as an example, and that small fillets then read a lower peak stress. When the target size sets it, it says to use a larger size. It gives no advised number, because the mesh had 0.81 to 1.39 times the estimate on the parts measured. [CAD document version 16 section 21](docs/packages/simcase/cad_document_v16.md#21-the-counts-in-the-element-limit-refusal), [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio: **요소 한도 거부가 까닭을 말합니다.** `CAD_MESH_LIMIT` `elements`는 코드와 키를 그대로 두고 `tetrahedra`, `volume_tetrahedra`, `whole`(셈이 한도를 넘은 뒤 멈췄으면 false), 실행의 `h_mm`와 `curve_tolerance_mm`를 더합니다. Studio는 멈춘 셈을 "적어도"로 말합니다. 작은 형상이 메시를 정하면 곡선 허용오차를 키우면 줄어든다고 말하고 지금 값의 두 배를 예로 들며, 그러면 작은 필렛의 최대 응력이 낮게 나온다고 말합니다. 목표 크기가 메시를 정하면 크기를 키우라고 말합니다. 권하는 수는 주지 않습니다: 잰 부품에서 메시가 추정의 0.81~1.39배였습니다. [CAD 문서 버전 16 21절](packages/simcase/cad_document_v16.md#21-요소-한도-거부의-수), [작업 공간](packages/simcase/workspace.md).
