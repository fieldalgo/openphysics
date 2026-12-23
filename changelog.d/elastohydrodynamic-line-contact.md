# Added

## English

- `galerkin.elastohydrodynamic`: **elastohydrodynamic lubrication of a line contact.** `solve_line_contact` computes the film, the pressure and the outlet between two elastic cylinders for a prescribed load, with Barus or Roelands viscosity and the Dowson–Higginson density, steady and isothermal, for smooth surfaces. Registered before the code and met: films within 0.05 % of a second solver of another method, within 0.7 % of four published values, and the pressure spike within 0.7 % in height. With a constant density the spike has no bounded height above a limit of the pressure-viscosity coefficient; the call then raises instead of returning a value set by the grid. Five new quantities in `physmat.units`. [Elastohydrodynamic line contact](docs/packages/galerkin/elastohydrodynamic.md).

## 한국어

- `galerkin.elastohydrodynamic`: **선접촉의 탄성유체윤활.** `solve_line_contact`은 정한 하중에서 두 탄성 원통 사이의 막, 압력, 출구를 계산합니다. Barus 또는 Roelands 점성과 Dowson–Higginson 밀도를 쓰며, 정상·등온이고 표면은 매끄럽다고 봅니다. 코드보다 먼저 등록한 기준을 충족합니다. 막은 다른 방법의 두 번째 풀이와 0.05 %, 발표된 네 값과 0.7 % 안에서 맞고, 압력 스파이크의 높이는 0.7 % 안에서 맞습니다. 밀도가 일정하면 압력-점성 계수의 한계 위에서 스파이크 높이에 한계가 없으며, 이때 격자가 정한 값을 돌려주지 않고 오류를 냅니다. `physmat.units`에 물리량 다섯 개가 늘었습니다. [탄성유체윤활 선접촉](packages/galerkin/elastohydrodynamic.md).
