# Changed

## English

- `galerkin`: the homogenization validation adds H4b, the Hashin–Shtrikman bounds at the fraction the mesh really holds. It is met in 22 of 24 runs and **registered, not met** on the two coarse meshes at f = 0.2, k_i/k_m = 0.1, where the discretization error is larger than the distance to the bound. H4 stays not met. No code changed. [Homogenization](docs/packages/galerkin/homogenization.md).

## 한국어

- `galerkin`: 균질화 검증에 H4b를 더했습니다. 메시가 실제로 담은 분율로 Hashin–Shtrikman 경계를 계산합니다. 24개 실행 중 22개가 충족이고, f = 0.2, k_i/k_m = 0.1의 거친 메시 둘은 이산화 오차가 경계까지의 거리보다 커 **등록, 미충족**입니다. H4는 미충족으로 남습니다. 코드는 그대로입니다. [균질화](packages/galerkin/homogenization.md).
