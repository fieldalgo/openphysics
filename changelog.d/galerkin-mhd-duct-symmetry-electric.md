# Fixed

## English

- `galerkin`, `simcase`: **A wrong electric condition on a symmetry side of a liquid-metal duct is no longer solved without a word.** `solve_mhd_duct` and `flow.mhd_duct2d` take the condition of a `velocity_symmetry` side from the field: potential 0 where the field lies along the side, no electrode where it crosses. What contradicts the symmetry is refused. In a lithium duct at Hartmann number 100 a forgotten potential gave a pressure gradient 7 to 25 % too low, a potential on the wrong side 3 to 27 times the right one. [Liquid-metal ducts](docs/packages/galerkin/mhd_duct.md).

## 한국어

- `galerkin`, `simcase`: **액체금속 관로에서 대칭면의 전기 조건이 틀리면 더는 말없이 풀지 않습니다.** `solve_mhd_duct`와 `flow.mhd_duct2d`는 `velocity_symmetry` 변의 조건을 자기장에서 정합니다. 자기장이 변을 따라가면 전위 0이고, 가로지르면 전극을 둘 수 없습니다. 대칭에 어긋나는 조건은 거부합니다. Hartmann 수 100인 리튬 관로에서 전위를 빠뜨리면 압력 기울기가 7~25 % 낮았고, 엉뚱한 변에 전위를 주면 옳은 값의 3~27배였습니다. [액체금속 관로](packages/galerkin/mhd_duct.md).
