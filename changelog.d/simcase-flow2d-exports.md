# Added

## English

- `simcase`: **2D flow, mesh once and solve on it.** `simcase.flow2d_mesh(doc)` returns the region mesh and region materials a `flow.stokes2d` or `flow.navier_stokes2d` document meshes, and `simcase.solve_flow2d(doc, meshed)` solves on it with the corner split, equal to `run` bit for bit. The flow2d page also explains why a pressure-only end does not give developed Poiseuille flow next to it. [2D flow](docs/packages/simcase/flow2d.md).

## 한국어

- `simcase`: **2D 흐름, 한 번 메시하고 그 위에서 풀기.** `simcase.flow2d_mesh(doc)`는 `flow.stokes2d`나 `flow.navier_stokes2d` 문서의 영역 메시와 영역 재료를 돌려주고, `simcase.solve_flow2d(doc, meshed)`는 모서리 분할을 거쳐 그 위에서 풀며 결과는 `run`과 비트 단위로 같습니다. flow2d 문서는 압력만 준 끝 옆에서 발달한 푸아죄유 흐름이 되지 않는 까닭도 설명합니다. [2D 흐름](packages/simcase/flow2d.md).
