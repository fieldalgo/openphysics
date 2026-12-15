# Added

## English

- `galerkin`: **`ThermoelasticOperator3D` solves one body at several temperatures with one operator.** It takes the arguments of `solve_thermoelasticity_3d` without the thermal ones; each `solve(temperature=..., ...)` returns what `solve_thermoelasticity_3d` returns for the same arguments, to the bit, while the operator is assembled once and, on the direct path, factored once. Above 10,000 free unknowns each solve is iterated as a new one would be and a direct factorization, once needed, is kept. [3D thermoelasticity](docs/packages/galerkin/thermoelasticity3d.md).

## 한국어

- `galerkin`: **`ThermoelasticOperator3D`는 연산자 하나로 한 물체를 여러 온도에서 풉니다.** 인수는 `solve_thermoelasticity_3d`에서 열 관련 인수를 뺀 것이며, `solve(temperature=..., ...)`는 같은 인수의 `solve_thermoelasticity_3d`와 비트까지 같은 결과를 주면서 연산자를 한 번 조립하고 직접 풀이 경로에서는 한 번만 분해합니다. 자유 미지수가 10,000개를 넘으면 풀이마다 새 풀이처럼 반복하고, 필요해진 직접 분해는 다시 씁니다. [3D 열탄성](packages/galerkin/thermoelasticity3d.md).
