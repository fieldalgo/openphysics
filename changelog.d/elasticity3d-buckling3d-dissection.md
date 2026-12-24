# Changed

## English

- `galerkin`: **Direct 3D elasticity and buckling solves are two to three times faster on compact meshes.** The supported stiffness is eliminated in a nested-dissection order of its nodes. A cube of ten-node tetrahedra with 46,875 displacement components solves in 11 s and 0.77 GiB instead of 35 s and 1.13 GiB, and a buckling plate with 125,775 components in 49 s instead of 127 s. Small, thin and slender meshes keep the previous factor and the same bits; a factor that fails its checks is made again as before. Answers change by rounding, by at most 1.4e-10 in 72 compared elastic solves and 2e-10 in the load factors. [3D elasticity](docs/packages/galerkin/elasticity3d.md), [3D buckling](docs/packages/galerkin/buckling3d.md).

## 한국어

- `galerkin`: **3D 탄성과 좌굴의 직접 풀이가 뭉툭한 메시에서 두세 배 빨라집니다.** 지지된 강성 행렬을 절점의 중첩 분할 순서로 소거합니다. 변위 성분 46,875개인 10절점 사면체 정육면체는 35초, 1.13 GiB 대신 11초, 0.77 GiB에, 성분 125,775개인 판의 좌굴은 127초 대신 49초에 풀립니다. 작거나 얇거나 가는 메시는 이전 분해와 비트를 그대로 둡니다. 확인을 통과하지 못한 분해는 전처럼 다시 합니다. 답은 반올림만큼 바뀝니다. 견준 탄성 풀이 72개에서 많아야 1.4e-10, 하중 계수에서 2e-10입니다. [3D 탄성](packages/galerkin/elasticity3d.md), [3D 좌굴](packages/galerkin/buckling3d.md).
