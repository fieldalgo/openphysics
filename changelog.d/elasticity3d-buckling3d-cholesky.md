# Changed

## English

- `galerkin`: **Direct 3D elasticity, buckling and topology optimization are two to nine times faster on compact meshes, and use up to half the memory.** Their positive definite stiffness is factored by a Cholesky factor of its own, dense fronts on the separators of the mesh, with no new dependency. A cube of ten-node tetrahedra with 46,875 displacement components solves in 3.3 s and 0.60 GiB instead of 30 s and 1.13 GiB, a buckling plate with 125,775 components in 26 s instead of 100 s, and 20 updates of a topology optimization with 22,491 components take 21 s instead of 40 s. Small and slender meshes keep the previous factor and the same bits, and so does a matrix the new factor refuses. Answers change by rounding, by at most 7.7e-11 in 72 compared elastic solves. [3D elasticity](docs/packages/galerkin/elasticity3d.md), [3D buckling](docs/packages/galerkin/buckling3d.md), [3D topology optimization](docs/packages/galerkin/topology_optimization3d.md).

## 한국어

- `galerkin`: **3D 탄성, 좌굴, 위상 최적화의 직접 풀이가 뭉툭한 메시에서 2~9배 빨라지고 메모리를 많게는 절반만 씁니다.** 양의 정부호인 강성 행렬을 자체 촐레스키로 분해합니다. 메시의 분리자마다 밀집 블록을 두며, 새 의존성은 없습니다. 변위 성분 46,875개인 10절점 사면체 정육면체는 30초, 1.13 GiB 대신 3.3초, 0.60 GiB에, 성분 125,775개인 판의 좌굴은 100초 대신 26초에 풀립니다. 성분 22,491개인 위상 최적화의 갱신 20번은 40초 대신 21초가 걸립니다. 작거나 가는 메시와 새 분해가 거절한 행렬은 이전 분해와 비트를 그대로 둡니다. 답은 반올림만큼 바뀌며, 견준 탄성 풀이 72개에서 많아야 7.7e-11입니다. [3D 탄성](packages/galerkin/elasticity3d.md), [3D 좌굴](packages/galerkin/buckling3d.md), [3D 위상 최적화](packages/galerkin/topology_optimization3d.md).
