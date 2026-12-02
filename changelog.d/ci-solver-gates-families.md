# Added

## English

- CI: **the heat and elastic solver gates and the quadratic heat Q4 check run on main pushes.** Three main-only jobs run the main tier of the iterative solves: `heat3d-solver-gates` (the nine cases of `tests/simcase/test_thermal_steady3d_solver_gates.py` against G1–G5) and `heat3d-solver-hard` (its hard cases H1–H5), with `OPENPHYSICS_HEAT3D_SOLVER_GATES=1`, and `elastic3d-solver-gates` (the five large cases and T11's other loads of `tests/galerkin/test_elasticity3d_iterative_solve.py`), with `OPENPHYSICS_ELASTIC3D_SOLVER_GATES=1`. `geometry3d-full-count-transient` also runs Q4 of the quadratic 3D heat solve on the pair 8 to 16. Each job checks in its JUnit report that exactly its tests ran, and the gate needs all of them. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **열과 탄성의 풀이 관문, 이차 열 Q4 검사가 main push에서 돕니다.** main 전용 job 세 개가 반복 풀이의 main 등급을 돌립니다. `OPENPHYSICS_HEAT3D_SOLVER_GATES=1`로 `heat3d-solver-gates`(`tests/simcase/test_thermal_steady3d_solver_gates.py`의 아홉 사례를 G1–G5에 대고)와 `heat3d-solver-hard`(그 어려운 사례 H1–H5)를, `OPENPHYSICS_ELASTIC3D_SOLVER_GATES=1`로 `elastic3d-solver-gates`(`tests/galerkin/test_elasticity3d_iterative_solve.py`의 큰 사례 다섯 개와 T11의 나머지 하중)를 돌립니다. `geometry3d-full-count-transient`도 이차 3D 열 풀이 Q4의 쌍 8→16을 돌립니다. 각 job은 JUnit 보고서에서 자기 시험이 정확히 돌았는지 확인하고, gate는 이 job을 모두 요구합니다. [개발 안내](development.md#ci가-돌리는-것).
