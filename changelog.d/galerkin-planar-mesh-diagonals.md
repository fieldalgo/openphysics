# Added

## English

- `galerkin`: **`diagonals="alternating"` for `rectangle_mesh`, `layered_rectangle_mesh` and `annulus_mesh`.** Neighbouring cells are cut along opposite diagonals, so that a symmetric problem gives a symmetric answer. On the default meshes, which have not changed, a block pressed from above is asymmetric by 1.9 % on 8 × 8 cells and 0.3 % on 32 × 32. A new page gives the measured sizes and says when to use which. [Cell diagonals](docs/packages/galerkin/mesh_diagonals.md).

## 한국어

- `galerkin`: **`rectangle_mesh`, `layered_rectangle_mesh`, `annulus_mesh`의 `diagonals="alternating"`.** 이웃한 칸을 서로 다른 대각선으로 잘라, 대칭인 문제가 대칭인 답을 냅니다. 바뀌지 않은 기본 메시에서는 위에서 누른 블록의 답이 8 × 8칸에서 1.9 %, 32 × 32칸에서 0.3 % 비대칭입니다. 새 페이지에 측정한 크기와 고르는 기준이 있습니다. [칸 대각선](packages/galerkin/mesh_diagonals.md).
