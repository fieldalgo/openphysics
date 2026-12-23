# Fixed

## English

- `galerkin`: **steady flows pushed through long thin channels are no longer returned before convection is balanced.** The pressure's terms are so large there that the Stokes velocity met the normalized residual `1e-10`, and answers off by up to `9e-4` of the largest speed came back without notice at ordinary Reynolds numbers. `solve_navier_stokes`, `solve_navier_stokes_3d` with the direct solver and `solve_non_newtonian_flow` now also estimate the velocity's error and take further Newton steps until it is below `1e-8` or at the rounding of the system. Of 63 registered 2D cases (a square with a channel 1 to 100 long and `1e-3` to `1e-1` high, Re 0.1 to 32), 13 were more than `1e-7` off before, the worst `9e-4`; now all are within `9e-9`, with at most two more steps and none refused. No tolerance changes. Flows that had converged keep their bits. [Page](docs/packages/galerkin/navier_stokes.md#convergence-of-the-velocity).

## 한국어

- `galerkin`: **길고 얇은 채널로 밀어내는 정상 유동을 대류가 맞기 전에 돌려주지 않습니다.** 압력 항이 너무 커서 Stokes 속도도 정규화 잔차 `1e-10`을 만족했고, 평범한 레이놀즈 수에서 가장 큰 속력의 `9e-4`까지 틀린 답이 아무 말 없이 나왔습니다. `solve_navier_stokes`, 직접 풀이를 쓰는 `solve_navier_stokes_3d`, `solve_non_newtonian_flow`가 이제 속도의 오차도 추정해, `1e-8` 아래로 내려가거나 계의 반올림 수준에 닿을 때까지 Newton 단계를 더 밟습니다. 등록한 2D 사례 63개(길이 1–100, 높이 `1e-3`–`1e-1`인 채널이 붙은 정사각형, Re 0.1–32) 가운데 전에는 13개가 `1e-7` 넘게, 가장 나쁜 것은 `9e-4` 틀렸고, 이제 모두 `9e-9` 안이며 단계는 많아야 둘 늘고 거부는 없습니다. 허용 오차는 바뀌지 않습니다. 이미 수렴하던 유동은 비트까지 같습니다. [문서](packages/galerkin/navier_stokes.md#속도의-수렴).
