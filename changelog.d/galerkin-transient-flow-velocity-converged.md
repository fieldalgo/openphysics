# Fixed

## English

- `galerkin`: **time steps of flows pushed through long thin channels are no longer taken before convection is balanced.** As in steady flow, the Stokes-like first velocity of a step met the normalized residual `1e-10`, off by up to `4e-4` of the largest speed. `solve_transient_navier_stokes` (also on a moving mesh and inside `solve_transient_fsi_2d`), `solve_transient_navier_stokes_3d` with the direct solver and `solve_two_phase_flow` now also ask at every step whether the velocity has converged, and take another Newton solve if not. Long steps of a slow flow under gravity, up to 160 % off, are corrected too. Most steps need none: of 248 runs in the existing tests 247 keep their bits, and the question takes about 1 % of the time. [Page](docs/packages/galerkin/transient_navier_stokes.md#convergence-of-the-velocity-in-a-step).

## 한국어

- `galerkin`: **길고 얇은 채널로 밀어내는 유동의 시간 단계를 대류가 맞기 전에 끝내지 않습니다.** 정상 유동과 마찬가지로, 단계의 첫 속도가 가장 큰 속력의 `4e-4`까지 틀린 채 정규화 잔차 `1e-10`을 만족했습니다. `solve_transient_navier_stokes`(움직이는 메시와 `solve_transient_fsi_2d` 안에서도), 직접 풀이를 쓰는 `solve_transient_navier_stokes_3d`, `solve_two_phase_flow`가 이제 단계마다 속도도 수렴했는지 묻고, 아니면 Newton을 더 풉니다. 중력 아래에서 느린 유동을 긴 단계로 풀 때 160 %까지 틀리던 것도 바로잡힙니다. 대부분의 단계는 더 풀지 않습니다. 기존 시험의 풀이 248개 가운데 247개는 비트까지 같고, 묻는 데 드는 시간은 약 1 %입니다. [문서](packages/galerkin/transient_navier_stokes.md#단계-안에서-속도의-수렴).
