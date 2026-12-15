# Added

## English

- `simcase`: **`flow.stokes2d` documents: steady creeping flow on the material regions of a `2d` or `axisymmetric` component**, solved with galerkin's Taylor–Hood Stokes solver. Materials give `dynamic_viscosity`; the physics entry gives `prescribed_velocity` (at least one boundary), `traction` and `body_force_density` as constant vectors; other boundaries are stress-free and reported. **A point two `prescribed_velocity` names share takes the value of the name written first**, so write walls before an inlet or a driven lid; the summary counts these points. Triangles whose three vertices all carry a prescribed velocity, which Taylor–Hood cannot take, are split at their centroid before the solve; the saved mesh is the split one and the summary gives the count. Results: velocity at the P2 points, pressure, flow rate per boundary, wall-shear range, dissipation (and the axial reaction on an axisymmetric component). Studio and VTU export do not take these documents. Examples `flow_channel_post.json` and `flow_pipe_axisymmetric.json` ([details](docs/packages/simcase/flow2d.md)).
- `physmat`: the quantity `velocity` may be written in documents (`places` gains `document`); `unit_tables.json` regenerated.

## 한국어

- `simcase`: **`flow.stokes2d` 문서: `2d` 또는 `axisymmetric` 구성 요소의 재료 영역에서 정상 크리핑 유동**을 galerkin의 Taylor–Hood Stokes 풀이기로 풉니다. 재료는 `dynamic_viscosity`, 물리 항목은 `prescribed_velocity`(경계 하나 이상), `traction`, `body_force_density`를 상수 벡터로 줍니다. 나머지 경계는 응력 없음이며 알립니다. **두 `prescribed_velocity` 이름이 함께 갖는 점은 먼저 적힌 이름의 값을 받으므로**, 입구나 움직이는 뚜껑보다 벽을 먼저 적으세요. 요약이 그런 점을 셉니다. 세 꼭짓점이 모두 속도 지정인 삼각형(Taylor–Hood가 받지 못함)은 풀기 전에 무게중심에서 나누며, 저장된 메시는 나눈 메시이고 요약에 개수가 있습니다. 결과: P2 점의 속도, 압력, 경계별 유량, 벽 전단 범위, 소산(축대칭은 축 방향 반력). Studio와 VTU 내보내기는 이 문서를 받지 않습니다. 예제 `flow_channel_post.json`, `flow_pipe_axisymmetric.json`([자세히](packages/simcase/flow2d.md)).
- `physmat`: `velocity` 양을 문서에 쓸 수 있습니다(`places`에 `document` 추가). `unit_tables.json`을 다시 생성했습니다.
