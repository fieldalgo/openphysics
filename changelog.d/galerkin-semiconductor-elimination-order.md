# Fixed

## English

- `galerkin`: **Strong inversion converges in `solve_drift_diffusion`.** The cause of the stall was the sparse LU's elimination order, not the stopping rule: with SciPy's default (COLAMD, partial pivoting) a pivot in the inversion layer could be formed by cancelling large entries and keep no correct digit. The Newton solve now uses SuperLU's minimum-degree order of A + A^T with the diagonal as pivots; a call that stops early is rerun with the default solve, a ramp tries the default solve once before it gives up, and `solver["elimination_fallbacks"]` counts the reruns. A MOS capacitor at 1 and 2 V is within 1e-3 V of the Poisson–Boltzmann first integral (at most 0.08 mV) on a graded interface mesh of 0.08–0.02 nm cells; uniform 0.5 nm cells leave up to 15.9 mV at 2 V. Other devices give the same currents to 4.5e-16 with the same iterations, and the 20,301-node diode is slightly faster and smaller. Studio's 2D page no longer says that a gate sweep's stop is a known limit. [Elimination order](docs/packages/galerkin/semiconductor.md#elimination-order).

## 한국어

- `galerkin`: **`solve_drift_diffusion`에서 강한 반전이 수렴합니다.** 멈춤의 원인은 멈춤 규칙이 아니라 희소 LU의 소거 순서였습니다. SciPy 기본값(COLAMD, 부분 피벗)에서는 반전층의 피벗이 큰 항을 빼서 만들어져 맞는 자릿수가 남지 않을 수 있었습니다. 이제 Newton 풀이는 A + A^T의 최소 차수 순서와 대각 피벗으로 SuperLU를 쓰고, 일찍 멈춘 호출은 기본 풀이로 다시 풀며, 램프는 포기하기 전에 기본 풀이로 한 번 더 풀고, `solver["elimination_fallbacks"]`가 그 재풀이를 셉니다. 1과 2 V의 MOS 커패시터는 0.08–0.02 nm 셀의 등급 계면 메시에서 Poisson–Boltzmann 첫 적분과 1e-3 V 안(최대 0.08 mV)에 듭니다. 균일 0.5 nm 셀에서는 2 V에서 15.9 mV까지 남습니다. 다른 소자는 같은 반복으로 전류가 4.5e-16까지 같고, 20,301 절점 다이오드는 조금 빠르고 작습니다. Studio의 2D 페이지는 더 이상 게이트 스윕의 멈춤을 알려진 한계라고 말하지 않습니다. [소거 순서](packages/galerkin/semiconductor.md#소거-순서).
