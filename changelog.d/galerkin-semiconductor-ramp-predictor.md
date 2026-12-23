# Fixed

## English

- `galerkin`: **A reverse sweep of `solve_drift_diffusion` no longer crawls.** In reverse bias a minority carrier's quasi-Fermi deviation grows by about dV/V_T per step, which Newton covered at about 1 V_T per iteration while the step limit held every other unknown back; a 100 um power diode swept to -150 V in 1 V steps did not finish within 400 s. Each ramp step now starts from a secant predictor (linear extrapolation of psi and the quasi-Fermi potentials from the last two converged points), a predicted step that fails is tried again from the last converged state before the step is halved, and a sweep that still stops is run again from equilibrium without the predictor, so a sweep that converges without it also converges with it (near a turning point predicted steps can use up the halvings where plain ones jump past it). The same diode takes 12 s, with the same currents as small unpredicted steps. [Bias ramp](docs/packages/galerkin/semiconductor.md#contacts-and-the-solution).

## 한국어

- `galerkin`: **`solve_drift_diffusion`의 역방향 스윕이 더 이상 기어가지 않습니다.** 역바이어스에서 소수 운반자의 준페르미 편차는 단계마다 약 dV/V_T씩 커지는데, Newton은 한 번에 약 1 V_T씩만 옮겼고 단계 제한이 다른 미지수를 모두 붙잡았습니다. 100 um 전력 다이오드를 1 V 단계로 -150 V까지 스윕하면 400 s 안에 끝나지 않았습니다. 이제 램프의 각 단계는 할선 예측기(마지막으로 수렴한 두 점에서 psi와 준페르미 전위의 선형 외삽)에서 시작하고, 예측한 단계가 실패하면 단계를 반으로 줄이기 전에 마지막으로 수렴한 상태에서 다시 풀며, 그래도 멈춘 스윕은 평형에서부터 예측기 없이 다시 풀어 예측기 없이 수렴하는 스윕은 예측기가 있어도 수렴합니다(전환점 근처에서는 예측한 단계가 반으로 줄이기를 다 써 버리는데 예측 없는 단계는 그 점을 건너뛸 수 있음). 같은 다이오드가 12 s에 끝나며, 전류는 예측 없는 작은 단계의 결과와 같습니다. [바이어스 램프](packages/galerkin/semiconductor.md#접촉과-풀이).
