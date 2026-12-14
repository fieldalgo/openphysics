# Added

## English

- `galerkin`: `solve_elasticity_3d` and `solve_thermoelasticity_3d` take `preconditioner="diagonal"` (default, unchanged) or `"amg"`. With `"amg"` the iteration that solves supported systems above 10,000 free unknowns is preconditioned by one smoothed-aggregation V-cycle from the optional PyAMG (`pip install "galerkin[amg]"`), block size 3 also under roller supports, with the six rigid-body modes as near-null space; which systems are iterated, the acceptance and the factorization fallback are unchanged. On a steel cube from 13,872 to 345,744 unknowns it takes 56 to 106 iterations instead of 914 to 2,684, and is faster than the diagonal from about 200,000 unknowns on (one thread). Two preregistered criteria are **not met** and are recorded with their numbers: the weak-scaling ratio (1.89 against at most 1.6 from 16^3 to 48^3 cells) and the detection of a block size of 1 by the iteration-count bounds (60 and 88 against 62 and 92). A main-only CI job, `elastic3d-amg-gates`, runs the larger cases. [3D elasticity](docs/packages/galerkin/elasticity3d.md#optional-amg-preconditioner).

## 한국어

- `galerkin`: `solve_elasticity_3d`와 `solve_thermoelasticity_3d`가 `preconditioner="diagonal"`(기본값, 그대로) 또는 `"amg"`를 받습니다. `"amg"`이면 자유 미지수 10,000개를 넘는 지지된 계를 푸는 반복이 선택 의존성 PyAMG(`pip install "galerkin[amg]"`)의 평활 집합 V-사이클 한 번으로 전처리됩니다. 롤러 지지에서도 블록 크기 3이고, 근영공간은 강체 모드 여섯 개입니다. 어떤 계를 반복으로 푸는지, 수용 판정, 인수분해 대체는 그대로입니다. 미지수 13,872~345,744개의 강철 정육면체에서 반복은 914~2,684회 대신 56~106회이고, 미지수 약 200,000개부터 대각보다 빠릅니다(1스레드). 사전 등록한 기준 두 가지는 **충족하지 못했고** 수치와 함께 기록합니다: 약한 확장성 비(16^3에서 48^3 격자까지 1.6 이하 대신 1.89), 반복 수 상한이 블록 크기 1을 잡는지(상한 62와 92에 대해 60과 88). main 전용 CI job `elastic3d-amg-gates`가 큰 사례를 돌립니다. [3D 탄성](packages/galerkin/elasticity3d.md#선택-amg-전처리).
