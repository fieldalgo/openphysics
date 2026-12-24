# Fixed

## English

- `galerkin`, `simcase`: **harmonic responses beside an undamped or lightly damped resonance are no longer wrong without a sign of it.** The rounding of the assembled stiffness moves the resonance, and the equilibrium check did not see it: a bar 100 times as long as thick was 1e-4 wrong at 1e-5 from its first frequency, and slender bars closer to it by up to a factor of 10. Every frequency now measures the correction it still needs and applies it above 1e-8 of the displacement; `rounding_correction` says what is left, and `mechanics.harmonic3d` and `mechanics.transient3d` warn above 1e-6 (`W-ROUNDING-UNCERTAIN`). Other results keep their bits. This takes 3 % more time at 12,000 unknowns and 1 % at 44,000. [Beside a resonance](docs/packages/galerkin/structural_harmonic3d.md#beside-a-resonance).

## 한국어

- `galerkin`, `simcase`: **감쇠가 없거나 아주 작은 공진 옆의 조화 응답이 말없이 틀리던 것을 고쳤습니다.** 조립한 강성의 반올림이 공진을 옮기는데 평형 확인은 이를 보지 못했습니다. 길이가 두께의 100배인 막대는 첫 고유진동수에서 1e-5 떨어진 곳에서 1e-4 틀렸고, 더 가늘고 더 가까우면 최대 10배 틀렸습니다. 이제 주파수마다 아직 필요한 보정량을 재서 변위의 1e-8을 넘으면 보정하고, 남은 크기를 `rounding_correction`에 적습니다. 1e-6을 넘으면 `mechanics.harmonic3d`와 `mechanics.transient3d`가 경고합니다(`W-ROUNDING-UNCERTAIN`). 나머지 결과는 비트까지 그대로입니다. 시간은 미지수 1만 2천에서 3 %, 4만 4천에서 1 % 늘어납니다. [공진 옆](packages/galerkin/structural_harmonic3d.md#공진-옆).
