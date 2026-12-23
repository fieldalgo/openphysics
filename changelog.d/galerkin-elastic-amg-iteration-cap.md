# Changed

## English

- `galerkin`: **the 3D elastic AMG iteration stops at 2,500 iterations** (`ceil(100 n^(1/3))` when that is smaller; three fifths of it, 1,500, for the first solve while the factorization can follow; the summed budget is the cap times n / 10,000). The diagonal's cap (5,994 at 215,000 unknowns) let a system that AMG does not accept run for about half an hour, past a CAD run's time limit, before it was refused or factored. Accepted AMG solves measured on second-order CAD models took 204 to 680 iterations, so the first solve's limit is at least twice the largest. The diagonal iteration, the heat solve's AMG and every factored path are unchanged. `galerkin._spd_solve.RepeatedSolve` takes `cap`.
- `simcase` Studio: the order 2 `CAD_STRUCTURE` `unsolved` refusal also says to remove small features that keep the mesh fine, and that a model whose factorization fits the memory limit is factored instead.

## 한국어

- `galerkin`: **3D 탄성 AMG 반복이 2,500회에서 멈춥니다**(`ceil(100 n^(1/3))`이 더 작으면 그 값. 인수분해로 넘어갈 수 있을 때 첫 풀이는 그 5분의 3인 1,500회, 합산 예산은 상한 × n / 10,000). 대각의 상한(미지수 215,000개에서 5,994회)으로는 AMG가 받아들이지 않는 계가 약 30분, 곧 CAD 실행의 시간 한도를 넘겨 돈 뒤에야 거부되거나 분해되었습니다. 2차 CAD 모델에서 잰, AMG로 받아들여진 풀이는 204–680회였으므로 첫 풀이의 한도는 그 가장 큰 값의 두 배 이상입니다. 대각 반복, 열 풀이의 AMG, 모든 인수분해 경로는 그대로입니다. `galerkin._spd_solve.RepeatedSolve`가 `cap`을 받습니다.
- `simcase` Studio: order 2 `CAD_STRUCTURE` `unsolved` 거부가 메시를 잘게 만드는 작은 형상을 지우라는 말과, 인수분해가 메모리 한도에 들어가는 모델은 거부 대신 분해된다는 말도 합니다.
