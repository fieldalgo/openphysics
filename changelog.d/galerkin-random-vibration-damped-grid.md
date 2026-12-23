# Fixed

## English

- `galerkin`: **the automatic frequency grid of `solve_random_vibration_3d` stays fine when every mode is strongly damped.** The RMS of one mode was 0.4 % too large at a damping ratio of 1 and 11 % at 8; it is now within 1e-4 of the closed form up to 50. Results whose least damped mode has a ratio of 0.1 or less are unchanged bit for bit. [Frequency grid](docs/packages/galerkin/random_vibration3d.md).

## 한국어

- `galerkin`: **모든 모드의 감쇠가 클 때도 `solve_random_vibration_3d`의 자동 주파수 격자가 촘촘합니다.** 모드 하나의 RMS가 감쇠비 1에서 0.4 %, 8에서 11 % 크게 나왔습니다. 이제 50까지 닫힌 식과 1e-4 안에서 같습니다. 감쇠가 가장 작은 모드의 비가 0.1 이하인 결과는 비트까지 전과 같습니다. [주파수 격자](packages/galerkin/random_vibration3d.md).
