# Fixed

## English

- `galerkin`, `simcase`: **the force of one support of a shell could be wrong, by many times on a slightly tilted edge.** This concerns `support_force` and `support_moment` of `solve_shell` and `solve_laminated_shell`, and the entries of `supports` of a `mechanics.shell3d` result, since they came in on 2026-12-24 (`ecd41455d5`). It happened where two supports meet at a corner and one holds, on an edge that slopes or curves, some displacement components that are neither along nor across the shell's normal. A square plate clamped on one side with `uz` held on the two next to it gave the sloping side 46.6 µN instead of 2.21 µN at a tilt of 1 degree, 7.04 instead of 2.68 at 10 degrees and 5.48 instead of 4.91 at 45 degrees; the neighbouring side took the opposite error. On a curved roof the share grew with every refinement. Sums over all supports, displacements, stresses and `reaction_force` were right and do not change, nor do sides held in all three displacements and level or upright plates. Read the support forces of such edges again. [Shells](docs/packages/galerkin/shell.md#results).

## 한국어

- `galerkin`, `simcase`: **쉘의 지지 하나가 받는 힘이 틀릴 수 있었고, 조금 기운 모서리에서는 몇 배까지 틀렸습니다.** `solve_shell`과 `solve_laminated_shell`의 `support_force`와 `support_moment`, `mechanics.shell3d` 결과의 `supports` 항목이 해당하며, 이 값들이 들어온 2026-12-24(`ecd41455d5`)부터입니다. 두 지지가 꼭짓점에서 만나고, 그중 하나가 기울거나 굽은 모서리에서 쉘의 법선과 나란하지도 수직이지도 않은 변위 성분을 고정할 때 생겼습니다. 한 변을 완전히 고정하고 그 옆 두 변에서 `uz`를 고정한 정사각형 판에서 기운 변의 힘은 1도 기울기에서 2.21 µN 대신 46.6 µN, 10도에서 2.68 대신 7.04, 45도에서 4.91 대신 5.48이었습니다. 옆 변은 반대 부호의 오차를 가졌습니다. 굽은 지붕에서는 격자를 나눌수록 그 몫이 커졌습니다. 모든 지지의 합과 변위, 응력, `reaction_force`는 맞았고 바뀌지 않습니다. 변위 셋을 모두 고정한 변과 수평이거나 수직인 판도 바뀌지 않습니다. 그런 모서리의 지지 힘은 다시 읽으십시오. [쉘](packages/galerkin/shell.md#결과).
