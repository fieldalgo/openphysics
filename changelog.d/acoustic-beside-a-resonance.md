# Fixed

## English

- `galerkin`, `simcase`: **the acoustic pressure in long ducts beside a resonance is no longer wrong without a sign of it.** The rounding of the assembled stiffness moves the resonance: a duct 1000 times as long as wide was up to 5e-5 wrong at 1e-5 from it, and longer or closer ones by up to 4 %. The direct solve of `solve_acoustic_pressure_3d` now measures the correction it still needs, applies it above 1e-8 of the pressure, and refuses what stays uncertain by more than 1e-6, in ducts askew to the axes too. Solves with thin layers inside, which were up to 11 % wrong, and with a moving frame are corrected too. Other results keep their bits. [Beside a resonance](docs/packages/galerkin/acoustics3d.md#beside-a-resonance).

## 한국어

- `galerkin`, `simcase`: **긴 관의 공진 옆에서 음압이 말없이 틀리던 것을 고쳤습니다.** 조립한 강성의 반올림이 공진을 옮깁니다. 길이가 폭의 1000배인 관은 공진에서 1e-5 떨어진 곳에서 최대 5e-5, 더 길거나 더 가까우면 최대 4 % 틀렸습니다. 이제 `solve_acoustic_pressure_3d`의 직접 풀이가 아직 필요한 보정량을 재서, 압력의 1e-8을 넘으면 보정하고 1e-6보다 불확실하면 거부합니다. 축에 비스듬한 관도 같습니다. 안에 얇은 층이 있는 풀이(전에는 최대 11 % 틀림)와 골격이 움직이는 풀이도 보정합니다. 나머지 결과는 비트까지 그대로입니다. [공진 옆](packages/galerkin/acoustics3d.md#공진-옆).
