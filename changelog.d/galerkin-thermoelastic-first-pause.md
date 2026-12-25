# Added

## English

- `galerkin` 3D thermoelasticity: **`solve_thermoelasticity_3d` and `ThermoelasticOperator3D` take `first_pause=(iterations, decide)`.** On a `Mesh3D`, `decide(norms, target)` is asked once, at that iteration of the first conjugate-gradient run, as `solve_elasticity_3d` asks it: `True` factors the system there, before any AMG rescue, and anything else lets the run go on to the same iterations and bits. An operator asks at every solve that iterates; a solve answered `True` uses the one factorization the operator keeps, and no answer is carried to the next solve. [3D thermoelasticity](docs/packages/galerkin/thermoelasticity3d.md).

## 한국어

- `galerkin` 3D 열탄성: **`solve_thermoelasticity_3d`와 `ThermoelasticOperator3D`가 `first_pause=(iterations, decide)`를 받습니다.** `Mesh3D`에서 첫 켤레기울기 반복이 그 횟수에 이르면 `solve_elasticity_3d`처럼 `decide(norms, target)`를 한 번 묻습니다. `True`이면 AMG로 다시 풀기 전에 거기서 계를 인수분해하고, 그 밖의 답이면 같은 반복 횟수와 비트로 계속합니다. 연산자는 반복 풀이하는 풀이마다 묻고, `True`로 답한 풀이는 연산자가 간직한 하나의 인수분해를 쓰며, 답은 다음 풀이로 넘어가지 않습니다. [3D 열탄성](packages/galerkin/thermoelasticity3d.md).
