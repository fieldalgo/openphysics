# Added

## English

- `simcase`: **`solve_flow3d(doc, mesh)` and `check_flow3d(doc, mesh)`** solve a `flow.stokes3d` or `flow.navier_stokes3d` document on a kept mesh (`build_thermal3d_mesh`'s, or its arrays read back), bit for bit as `run`, and check it up to the solve (the corner split and the size bound), returning the solve mesh's tetrahedra, nodes and unknowns. [3D flow: mesh once, solve on it](docs/packages/simcase/flow3d.md#mesh-once-solve-on-it-python).

## 한국어

- `simcase`: **`solve_flow3d(doc, mesh)`와 `check_flow3d(doc, mesh)`**는 `flow.stokes3d`나 `flow.navier_stokes3d` 문서를 보관한 메시(`build_thermal3d_mesh`의 결과나 그 배열을 다시 읽은 것) 위에서 `run`과 비트 단위로 같게 풀고, 풀기 직전까지(모서리 분할과 크기 한도) 검사해 풀이 메시의 사면체, 절점, 미지수 수를 돌려줍니다. [3D 유동: 한 번 메시하고 그 위에서 풀기](packages/simcase/flow3d.md#한-번-메시하고-그-위에서-풀기python).
