# Added

## English

- `galerkin`: `preconditioner="diagonal_then_amg"` for the static 3D elastic solves: **where the diagonal's iteration does not converge, AMG is tried once before a factorization is built**. What the diagonal solves keeps its bits. A small, nearly incompressible model can be slower: 45,000 unknowns at Poisson ratio 0.499 took 30 s instead of 21 s (at 0.49, 11 s instead of 18.5 s). [Elasticity](docs/packages/galerkin/elasticity3d.md#amg-only-where-the-diagonal-does-not-converge-diagonal_then_amg).
- Studio CAD: a first-order structural or thermo-structural study that solves its structure once uses it where PyAMG is installed and the structure has at least 262,116 free unknowns, so that a large part whose iteration stalls takes less memory and time than its factorization. Below that size the factorization stays, which was faster on the model that sets the threshold (NIST CTC-05: AMG 1.18 times slower at 210,552, 1.01 at 262,116; the slowest of three runs each); a compact body below it factors at a cost AMG would beat. Coupled thermo-elastic runs solve as before. The rule that accepts a solution is unchanged.
- `simcase`: `solve_linear_elastic3d` and `LinearElastic3D` take `preconditioner`; their default solves as before. `one_solve_preconditioner(free)` gives the value Studio uses for a structure solved once.

## 한국어

- `galerkin`: 정적 3D 탄성 풀이에 `preconditioner="diagonal_then_amg"`를 더했습니다. **대각 전처리의 반복이 수렴하지 않으면 인수분해를 하기 전에 AMG를 한 번 시도합니다.** 대각으로 풀리는 계의 결과는 비트까지 그대로입니다. 거의 비압축인 작은 모델은 느려질 수 있습니다. 푸아송 비 0.499, 미지수 45,000개에서 21초가 30초가 됐습니다(0.49에서는 18.5초가 11초). [탄성](packages/galerkin/elasticity3d.md#대각으로-수렴하지-않을-때만-amg-diagonal_then_amg).
- Studio CAD: 구조를 한 번만 푸는 1차 구조 스터디와 열-구조 스터디가 PyAMG가 설치되어 있고 구조의 자유 미지수가 262,116개 이상이면 이 방법을 씁니다. 그보다 작으면 인수분해를 그대로 씁니다. 기준을 정한 모델(NIST CTC-05)에서 그쪽이 빨랐기 때문입니다(210,552개에서 AMG 1.18배, 262,116개에서 1.01배, 각각 세 번 중 가장 느린 값). 그보다 작은 꽉 찬 바디는 AMG가 더 싸게 풀 것을 인수분해로 풉니다. 반복이 멈춘 큰 부품을 인수분해보다 적은 메모리와 시간으로 풉니다. 결합 열탄성 실행은 전과 같이 풉니다. 해를 받아들이는 기준은 그대로입니다.
- `simcase`: `solve_linear_elastic3d`와 `LinearElastic3D`가 `preconditioner`를 받습니다. 기본값은 전과 같이 풉니다. `one_solve_preconditioner(free)`는 Studio가 한 번만 푸는 구조에 쓰는 값을 줍니다.
