# Added

## English

- `simcase`: **`mesh.cell_diagonals` of `mechanics.plate2d`** chooses how the grid cells are cut into triangles: `"one_direction"`, the default, or `"alternating"`. With alternating diagonals a mirrored load gives the mirrored answer (within 5e-14; 1 % apart on 16 × 16 cells by default). It is not more accurate in general, and the default is unchanged, to the bit. [The plate's grid](docs/packages/simcase/mechanics_shell.md#the-plates-grid).

## 한국어

- `simcase`: **`mechanics.plate2d`의 `mesh.cell_diagonals`**로 격자 칸을 삼각형으로 자르는 방식을 고릅니다: 기본값 `"one_direction"` 또는 `"alternating"`. 대각선을 번갈아 놓으면 거울처럼 뒤집은 하중이 뒤집은 답을 줍니다(5e-14 안. 기본값은 16 × 16칸에서 1 % 어긋남). 대체로 더 정확해지는 것은 아니며, 기본값의 결과는 비트까지 그대로입니다. [판의 격자](packages/simcase/mechanics_shell.md#판의-격자).
