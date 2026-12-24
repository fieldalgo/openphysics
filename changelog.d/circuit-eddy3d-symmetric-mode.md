# Changed

## English

- `galerkin`: **3D transient eddy currents coupled to a circuit factor several times faster and in less memory.** `solve_circuit_eddy_current_3d` now uses SuperLU's symmetric mode for its symmetric positive definite field matrix: a box of 11,232 cotree unknowns factors in 0.24 s instead of 1.75 s, with 2.8 instead of 7.8 million stored entries. Every solve keeps its residual check. Fields change by rounding, by at most 1.8e-13 of the largest value in 5,343 compared solves. [3D circuit eddy currents](docs/packages/galerkin/circuit_eddy_current_3d.md).

## 한국어

- `galerkin`: **회로와 결합한 3D 과도 와전류의 분해가 몇 배 빨라지고 메모리를 덜 씁니다.** `solve_circuit_eddy_current_3d`가 대칭 양정부호인 장 행렬에 SuperLU의 대칭 모드를 씁니다. 코트리 미지수 11,232개인 상자의 분해가 1.75초에서 0.24초로, 저장하는 자리가 780만에서 280만으로 줄었습니다. 풀이마다 하던 잔차 검사는 그대로입니다. 장은 반올림만큼 바뀌며, 견준 풀이 5,343번에서 가장 큰 값의 1.8e-13 이하입니다. [3D 회로 결합 와전류](packages/galerkin/circuit_eddy_current_3d.md).
