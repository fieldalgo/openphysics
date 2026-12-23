# Fixed

## English

- `simcase`: **`em.magnetostatics2d` refuses two different potentials on the same edges.** The name written first won without a word. Equal values are accepted. [Magnetostatics](docs/packages/simcase/em_magnetostatics2d.md).
- `galerkin`, `simcase`: **Darcy flow and poroelasticity refuse one prescribed pressure, or one displacement component, under two names for the same edges.** The solution was right, but the reported flow and reaction force were split between the two names. [Porous flow](docs/packages/galerkin/porous_flow.md), [poroelasticity](docs/packages/galerkin/poroelasticity.md).

## 한국어

- `simcase`: **`em.magnetostatics2d`가 같은 변의 서로 다른 두 퍼텐셜을 거부합니다.** 전에는 먼저 쓴 이름이 아무 말 없이 이겼습니다. 같은 값은 받아들입니다. [정자기](packages/simcase/em_magnetostatics2d.md).
- `galerkin`, `simcase`: **다르시 유동과 다공 탄성이 같은 변의 두 이름에 준 지정 압력이나 변위 성분을 거부합니다.** 해는 맞았지만 보고하는 유량과 반력이 두 이름으로 나뉘었습니다. [다공성 유동](packages/galerkin/porous_flow.md), [다공 탄성](packages/galerkin/poroelasticity.md).
