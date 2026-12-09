# Changed

## English

- `simcase`: **Studio CAD meshes and heat runs say why they fail.** A mesh whose tetrahedra are too flat to solve (smallest volume over the local size cubed below 1e-12) is refused as `CAD_MESH_QUALITY` with reason `sliver` and that ratio, before any solve; a tetrahedron's orientation near zero is now decided exactly, so rounding never refuses a valid one. When the mesher fails on a valid model, the refusal is `CAD_MESH_QUALITY` with reason `mesher` and the stage that failed (boundary recovery, point insertion, rounding, or one of our own defects) instead of the mesher's English text. A heat solve refused at its heat balance is `CAD_HEAT` with reason `balance` and the ratio that failed. Meshing runs in the worker's millimetres, so tilted planar faces stay coplanar. [CAD document version 6, sections 8–10](docs/packages/simcase/cad_document_v6.md).

## 한국어

- `simcase`: **Studio CAD 메시와 열해석이 실패 이유를 알려 줍니다.** 풀 수 없을 만큼 납작한 사면체가 있는 메시(국부 크기 세제곱에 대한 가장 작은 부피가 1e-12 미만)는 풀기 전에 이유 `sliver`와 그 비율로 `CAD_MESH_QUALITY` 거부합니다. 0에 가까운 사면체의 방향은 이제 정확히 정하므로 반올림 때문에 올바른 사면체를 거부하지 않습니다. 올바른 모델에서 메시 생성기가 실패하면 메시 생성기의 영어 문장 대신 이유 `mesher`와 실패한 단계(경계 복원, 점 삽입, 반올림, 또는 우리 쪽 결함)로 `CAD_MESH_QUALITY`를 냅니다. 열수지에서 거부된 열해석은 이유 `balance`와 실패한 비율로 `CAD_HEAT`를 냅니다. 메시는 작업기의 밀리미터로 만들어 기울어진 평면이 같은 평면에 머뭅니다. [CAD 문서 버전 6, 8–10절](packages/simcase/cad_document_v6.md).
