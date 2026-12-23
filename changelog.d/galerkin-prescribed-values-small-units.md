# Fixed

## English

- `galerkin.elasticity`, `galerkin.thermal`: **two different values for one node of a very small part are refused.** With tag keys, or `element_order=2`, a node or edge given two values was accepted when they differed by less than 1e-12 (m or K), and the first value was kept. For a 1 nm part that let a difference of a thousandth of its size pass. Near 0 the tolerance is now 1e-12 of the largest given value where that is below 1; above 1 it is unchanged. It is never larger than before, and accepted inputs give the same results. [P2 elasticity](docs/packages/galerkin/elasticity_p2.md), [P2 heat](docs/packages/galerkin/thermal_p2.md).

## 한국어

- `galerkin.elasticity`, `galerkin.thermal`: **아주 작은 부품에서도 한 절점에 준 서로 다른 두 값을 거부합니다.** 태그 키나 `element_order=2`를 쓸 때 한 절점이나 변에 준 두 값의 차가 1e-12(m 또는 K)보다 작으면 통과했고 먼저 온 값을 썼습니다. 1 nm 부품이면 크기의 1000분의 1만큼 다른 값도 통과했습니다. 이제 0 근처의 허용 차는 주어진 값 가운데 가장 큰 값이 1보다 작으면 그 값의 1e-12입니다. 1보다 크면 전과 같습니다. 허용 차가 전보다 커지는 경우는 없고, 받아들인 입력의 결과는 같습니다. [P2 탄성](packages/galerkin/elasticity_p2.md), [P2 열](packages/galerkin/thermal_p2.md).
