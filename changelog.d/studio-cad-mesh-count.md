# Added

## English

- `simcase` Studio: **count the tetrahedra before meshing.** `POST /api/model3d/cad/count` answers the element estimate at `{doc, h_mm, curve_tolerance_mm}` with nothing meshed: the keys of the element-limit refusal, the limit, and `margin`, the most a mesh has had over its estimate (1.39, set in `cad_mesh.MESH_OVER_ESTIMATE`). The mesh form's **Count tetrahedra** shows "about" or "at least" N against the limit. It says "expected to pass" only within the margin; otherwise the mesh may still be refused. [CAD document version 16 section 21.2](docs/packages/simcase/cad_document_v16.md#212-the-count-before-meshing), [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio: **메시를 만들기 전에 사면체를 셉니다.** `POST /api/model3d/cad/count`는 `{doc, h_mm, curve_tolerance_mm}`에서의 요소 추정을, 메시를 만들지 않고 답합니다: 요소 한도 거부의 키, 한도, 그리고 메시가 추정보다 가장 많았던 배수 `margin`(1.39, `cad_mesh.MESH_OVER_ESTIMATE`에서 정함). 메시 양식의 **사면체 세기**는 한도에 견준 "약" 또는 "적어도" N을 보입니다. 그 배수 안일 때만 "통과할 것으로 봅니다"라고 하고, 그 밖에는 그래도 거부될 수 있다고 합니다. [CAD 문서 버전 16 21.2절](packages/simcase/cad_document_v16.md#212-메시-전의-셈), [작업 공간](packages/simcase/workspace.md).
