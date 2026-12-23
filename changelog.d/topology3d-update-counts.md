# Changed

## English

- `galerkin`: the 3D topology optimization's faster update is also checked in counts, which no load on the machine moves: one factorization takes 0.357 times the multiplications of the earlier path (registered ≤ 0.5), and one update 4 filter products against 56 (registered fewer: met; ≤ 3: **registered, not met**). No code changed. [3D topology optimization](docs/packages/galerkin/topology_optimization3d.md).

## 한국어

- `galerkin`: 3D 위상 최적화의 빨라진 갱신을 기계의 부하에 흔들리지 않는 횟수로도 확인합니다. 분해 한 번의 곱셈 수는 이전 경로의 0.357배(등록 ≤ 0.5)이고, 갱신 한 번의 필터 곱은 56번에서 4번으로 줄었습니다(더 적음은 충족, ≤ 3은 **등록, 미충족**). 코드는 그대로입니다. [3D 위상 최적화](packages/galerkin/topology_optimization3d.md).
