# Fixed

## English

- `galerkin`: **buoyant flows through long thin channels are no longer returned before convection is balanced.** The pressure's terms are so large there that the normalized residual `1e-10` was met with the velocity still off, by up to `3e-3` of the largest speed on the 200 registered steady meshes (21 of them more than `1e-7` off), without notice; in time, by up to `1.2e-5` (38 of 200). `solve_buoyant_flow` and `solve_transient_buoyant_flow` now also estimate the error of the velocity and the temperature and take further Newton solves until it is below `1e-8`; the registered cases are now within `4e-8`. No flow that was solved before is refused, and a flow whose velocity had converged keeps its bits. Five of the 200 steady cases take 3, 3, 3, 4 and 21 more solves, and 3 of 507 transient steps 3, 3 and 4, over the registered limit of 2. [Page](docs/packages/galerkin/buoyant_flow.md#convergence-of-the-velocity-and-the-temperature).

## 한국어

- `galerkin`: **길고 얇은 채널을 지나는 부력 유동을 대류가 맞기 전에 돌려주지 않습니다.** 압력 항이 너무 커서 속도가 아직 틀린데도 정규화 잔차 `1e-10`을 만족했고, 등록한 정상 메시 200개에서 가장 큰 속력의 `3e-3`까지 틀린 답이 아무 말 없이 나왔습니다(21개가 `1e-7` 넘게 틀림). 과도 유동은 `1.2e-5`까지였습니다(200개 가운데 38개). `solve_buoyant_flow`와 `solve_transient_buoyant_flow`가 이제 속도와 온도의 오차도 어림해 `1e-8` 아래로 내려갈 때까지 Newton으로 더 풀며, 등록한 사례는 모두 `4e-8` 안입니다. 전에 풀리던 유동을 거부하지 않고, 속도까지 수렴하던 유동은 비트까지 같습니다. 정상 200개 가운데 다섯은 풀이가 3, 3, 3, 4, 21번, 과도 단계 507개 가운데 셋은 3, 3, 4번 늘어 등록한 한계 2를 넘습니다. [문서](packages/galerkin/buoyant_flow.md#속도와-온도의-수렴).
