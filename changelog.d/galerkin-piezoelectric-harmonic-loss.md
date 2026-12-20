# Added

## English

- `galerkin`: **material loss in the 3D piezoelectric harmonic response.** `solve_piezoelectric_harmonic_3d` takes `mechanical_loss_factor` (eta, `c^E (1 - i eta)`, the reciprocal of `Q_m`) and `loss_tangent` (tan delta, `eps^S (1 + i tan delta)`). Each is a scalar or a region table in `[0, 1]`. The losses are frequency independent, with the passive signs in `exp(-i omega t)`. With loss the response is finite at resonance; without it the lossless real solve runs unchanged, bit for bit. The thickness-mode response matches the lossless closed form with complex constants to `1.9e-6` off resonance (P2). The damped conductance peak matches it to `4.5e-7` in frequency and `5.7e-7` in half-power width. A 31 length bar gives `Delta f = eta f_peak` within `0.05 %`. Conductance is never negative. physmat adds `mechanical_loss_factor`. [3D piezoelectricity](docs/packages/galerkin/piezoelectric3d.md).

## 한국어

- `galerkin`: **3D 압전 조화 응답의 재료 손실.** `solve_piezoelectric_harmonic_3d`가 `mechanical_loss_factor`(eta, `c^E (1 - i eta)`, `Q_m`의 역수)와 `loss_tangent`(tan delta, `eps^S (1 + i tan delta)`)를 받습니다. 각각 스칼라 또는 `[0, 1]` 안의 영역 표입니다. 손실은 주파수와 무관하고, 부호는 `exp(-i omega t)`에서 수동 손실의 부호입니다. 손실이 있으면 공진에서도 응답이 유한하고, 없으면 손실 없는 실수 풀이를 그대로 실행해 비트까지 같습니다. 두께 모드 응답은 복소 상수로 쓴 무손실 닫힌 꼴과 공진 밖에서 `1.9e-6`(P2) 안에서 맞습니다. 감쇠된 전도도 봉우리는 진동수 `4.5e-7`, 반치폭 `5.7e-7` 안에서 맞습니다. 31 길이 막대는 `Delta f = eta f_peak`를 `0.05 %` 안에서 줍니다. 전도도는 음수가 되지 않습니다. physmat에 `mechanical_loss_factor`가 추가됩니다. [3D 압전](packages/galerkin/piezoelectric3d.md).
