# Added

## English

- `simcase`: **`mesh.cell_diagonals` of `mechanics.elasticity2d` rectangles**: `"one_direction"`, the default, or `"alternating"`. With an edge crack that a load only opens, one direction gives a false K_II of 0.1 to 0.6 % of K_I; alternating diagonals give 1e-5 to 2.5e-5, and a K_I 0.2 to 2.3 percentage points closer to the reference. Documents without the key give the same results, to the bit. [Cell diagonals](docs/packages/simcase/mechanics2d.md#cell-diagonals).

## 한국어

- `simcase`: **`mechanics.elasticity2d` 직사각형의 `mesh.cell_diagonals`**: 기본값 `"one_direction"` 또는 `"alternating"`. 하중이 가장자리 균열을 벌리기만 할 때, 한 방향 메시는 K_I의 0.1–0.6 %인 가짜 K_II를 냅니다. 번갈아 자르면 1e-5–2.5e-5이고 K_I도 기준값에 0.2–2.3 %포인트 더 가깝습니다. 키가 없는 문서의 결과는 비트까지 그대로입니다. [칸의 대각선](packages/simcase/mechanics2d.md#칸의-대각선).
