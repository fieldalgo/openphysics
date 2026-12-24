# Fixed

## English

- `galerkin`: **`solve_buoyant_flow(initial=...)` judges a start that already meets the residual.** A state that an earlier version had ended too early, 1 % off in its velocity in a long thin channel, came back after no solve and without a word. The start is now asked for its velocity and temperature like every later state; one that has converged is returned as it is. [Page](docs/packages/galerkin/buoyant_flow.md#convergence-of-the-velocity-and-the-temperature).

## 한국어

- `galerkin`: **`solve_buoyant_flow(initial=...)`가 이미 잔차를 만족하는 시작도 판정합니다.** 길고 얇은 채널에서 예전 버전이 너무 일찍 끝내 속도가 1 % 틀린 상태를 넣으면, 풀이 없이 아무 말 없이 그대로 돌아왔습니다. 이제 시작 상태에도 뒤의 상태처럼 속도와 온도가 수렴했는지 묻습니다. 수렴한 시작은 그대로 돌려줍니다. [문서](packages/galerkin/buoyant_flow.md#속도와-온도의-수렴).
