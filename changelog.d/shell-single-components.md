# Added

## English

- `galerkin`, `simcase`: **a shell edge can be given single displacements or rotations.** `prescribed={"top": {"ux": 1e-5}}` leaves the other five components free; before, a moved edge was always clamped. In a `mechanics.shell3d` document a held side takes values, `"held": {"right": {"ux": "0.1 mm"}}`. A shell that can still move is refused with the motion in words. [Shells](docs/packages/galerkin/shell.md).

## 한국어

- `galerkin`, `simcase`: **쉘의 변에 변위나 회전을 성분별로 줄 수 있습니다.** `prescribed={"top": {"ux": 1e-5}}`는 나머지 다섯 성분을 자유로 둡니다. 전에는 움직인 변이 언제나 고정단이었습니다. `mechanics.shell3d` 문서에서는 고정한 변에 값을 줍니다: `"held": {"right": {"ux": "0.1 mm"}}`. 아직 움직일 수 있는 쉘은 그 운동을 말로 알려 주며 거절합니다. [쉘](packages/galerkin/shell.md).
