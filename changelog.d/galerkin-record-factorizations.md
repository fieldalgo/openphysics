# Added

## English

- `galerkin`: **`galerkin.factorizations.record_factorizations` notes the size of the sparse factorizations a solve makes.** Inside it, the SuperLU factorizations of the 3D elastic equilibrium, the transient 3D heat integrator and the shared Dirichlet solve of the 3D electric and steady heat direct solves are noted with their rows and SuperLU's own count of stored entries, for measuring memory. Reading the count copies nothing, and a solve outside the manager is unchanged. See [the 3D elasticity page](docs/packages/galerkin/elasticity3d.md).

## 한국어

- `galerkin`: **`galerkin.factorizations.record_factorizations`가 풀이가 만드는 희소 분해의 크기를 기록합니다.** 그 안에서는 3차원 탄성 평형, 3차원 과도 열 적분기, 3차원 전기 풀이와 정상 열 직접 풀이가 쓰는 공용 디리클레 풀이의 SuperLU 분해를 행 수와 SuperLU가 센 저장 항목 수로 기록해 메모리 측정에 씁니다. 이 수를 읽어도 아무것도 복사하지 않으며, 관리자 밖의 풀이는 그대로입니다. [3차원 탄성 문서](packages/galerkin/elasticity3d.md)를 참고하세요.
