# Fixed

## English

- `galerkin`, `simcase`: **the harmonic response of piezoelectric solids beside an undamped or lightly damped resonance is no longer wrong without a sign of it.** The rounding of the assembled matrices moves the resonance of a slender body, and the residual check did not see it: a clamped bar 1000 times as long as thick was up to 7 % wrong at 1e-5 from its first resonance, and longer or closer ones by many times. `solve_piezoelectric_harmonic_3d` now measures the correction that the element stresses still ask for, applies it above 1e-8 of the solution, and refuses what stays uncertain by more than 1e-6. Other results keep their bits. [Beside a resonance](docs/packages/galerkin/piezoelectric3d.md#beside-a-resonance).

## 한국어

- `galerkin`, `simcase`: **감쇠가 없거나 아주 작은 공진 옆에서 압전 고체의 조화 응답이 말없이 틀리던 것을 고쳤습니다.** 조립한 행렬의 반올림이 가늘고 긴 물체의 공진을 옮기는데 잔차 확인은 이를 보지 못했습니다. 길이가 두께의 1000배인 한쪽 고정 막대는 첫 공진에서 1e-5 떨어진 곳에서 최대 7 %, 더 길거나 더 가까우면 몇 배까지 틀렸습니다. 이제 `solve_piezoelectric_harmonic_3d`가 요소 응력이 아직 요구하는 보정량을 재서, 답의 1e-8을 넘으면 보정하고 1e-6보다 불확실하면 거절합니다. 나머지 결과는 비트까지 그대로입니다. [공진 옆](packages/galerkin/piezoelectric3d.md#공진-옆).
