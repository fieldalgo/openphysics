# Fixed

## English

- `galerkin.elasticity`: **two different displacements for one node of a very small part are refused.** With tag keys, or `element_order=2`, a node or edge given two values was accepted when they differed by less than 1e-12 m, and the first value was kept. For a 1 nm part that let a difference of a thousandth of its size pass. Near 0 the tolerance is now 1e-12 of the extent of the mesh, at most 1 m, so it is never larger than before. Accepted inputs give the same results. [P2 elasticity](docs/packages/galerkin/elasticity_p2.md).

## 한국어

- `galerkin.elasticity`: **아주 작은 부품에서도 한 절점에 준 서로 다른 두 변위를 거부합니다.** 태그 키나 `element_order=2`를 쓸 때 한 절점이나 변에 준 두 값의 차가 1e-12 m보다 작으면 통과했고 먼저 온 값을 썼습니다. 1 nm 부품이면 크기의 1000분의 1만큼 다른 값도 통과했습니다. 이제 0 근처의 허용 차는 메시 폭(최대 1 m)의 1e-12입니다. 허용 차가 전보다 커지는 경우는 없고, 받아들인 입력의 결과는 같습니다. [P2 탄성](packages/galerkin/elasticity_p2.md).
