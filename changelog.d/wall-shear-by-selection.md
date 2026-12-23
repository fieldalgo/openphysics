# Fixed

## English

- `simcase`: **the wall shear stress of a wall named by a selection has the sign of its side.** A selection listed the wall's edges in mixed directions, so in `wall_shear_stress_range` of the 2D flow documents some edges had the opposite sign from the same wall named by its side (a channel wall with 1.5 to 7.6 Pa came out as -7.3 to 7.6 Pa). Whose numbers change sign: every wall of `flow.stokes2d` and `flow.navier_stokes2d` documents that a selection names, where the selection listed its edges against the side. Walls named by a side keep theirs. [2D flow](docs/packages/simcase/flow2d.md).

## 한국어

- `simcase`: **선택으로 부른 벽의 전단 응력이 옆면과 같은 부호를 가집니다.** 선택은 벽의 변을 섞인 방향으로 적었으므로, 2D 유동 문서의 `wall_shear_stress_range`에서 일부 변의 부호가 같은 벽을 옆면으로 불렀을 때와 반대였습니다(1.5~7.6 Pa인 수로 벽이 -7.3~7.6 Pa로 나옴). 부호가 바뀌는 것은 `flow.stokes2d`와 `flow.navier_stokes2d` 문서에서 선택으로 부른 벽 가운데 변을 옆면과 반대로 적은 것입니다. 옆면으로 부른 벽은 그대로입니다. [2D 유동](packages/simcase/flow2d.md).
