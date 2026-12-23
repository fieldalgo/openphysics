# Changed

## English

- `galerkin`, `simcase`: **3D flow solves say when a passage has too few cells across.** `solve_stokes_3d`, `solve_navier_stokes_3d` and `solve_transient_navier_stokes_3d` raise `CellsAcrossWarning` when fewer than 1.5 cells, counted with the largest ones there, lie across a passage between facing no-slip walls. One cell across was silent before: flow rate −36 % in a square duct and −29 % through a neck between chambers (two cells: −5.5 % and −5 %). The documents `flow.stokes3d`, `flow.navier_stokes3d`, `flow.transient_navier_stokes3d` and `thermal.conjugate3d` report it as `W-CELLS-ACROSS` at `mesh.element_size`. No result changes. It can warn where one cell is enough (wide parallel walls) and a silent solve can still be wrong: a triangular duct with one cell across gives no flow at all (−100 %) without a warning, and a pipe's coarse outline is not judged. [Limits](docs/packages/galerkin/stokes3d.md#limits).

## 한국어

- `galerkin`, `simcase`: **3D 흐름 풀이가 통로를 가로지르는 셀이 모자라면 알립니다.** `solve_stokes_3d`, `solve_navier_stokes_3d`, `solve_transient_navier_stokes_3d`는 마주 보는 점착 벽 사이의 통로를 가로지르는 셀이, 그곳의 가장 큰 셀로 세어 1.5개보다 적으면 `CellsAcrossWarning`을 냅니다. 전에는 한 셀이어도 말이 없었습니다: 유량이 정사각 덕트에서 −36 %, 방 사이의 목에서 −29 %(두 셀이면 −5.5 %와 −5 %). `flow.stokes3d`, `flow.navier_stokes3d`, `flow.transient_navier_stokes3d`, `thermal.conjugate3d` 문서는 이를 `mesh.element_size`의 `W-CELLS-ACROSS`로 알립니다. 결과는 바뀌지 않습니다. 한 셀로 충분한 곳(넓은 평행 벽)에서도 경고할 수 있고, 경고가 없어도 틀릴 수 있습니다: 가로지르는 셀이 하나인 삼각 덕트는 흐름이 아예 없는데도(−100 %) 경고가 없고, 관의 거친 윤곽은 판단하지 않습니다. [한계](packages/galerkin/stokes3d.md#한계).
