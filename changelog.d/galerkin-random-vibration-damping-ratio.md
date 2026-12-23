# Changed

## English

- `galerkin`: **`solve_random_vibration_3d` refuses a `modal_damping_ratio` of 1 or more**, as `response_spectrum3d` does. The ratio is a fraction of critical damping, and `2` for 2 % ran silently at 200 %. [Random vibration](docs/packages/galerkin/random_vibration3d.md).

## 한국어

- `galerkin`: **`solve_random_vibration_3d`가 1 이상인 `modal_damping_ratio`를 거부합니다.** `response_spectrum3d`와 같습니다. 이 값은 임계 감쇠에 대한 비인데, 2 %를 `2`로 적으면 200 %로 말없이 풀렸습니다. [무작위 진동](packages/galerkin/random_vibration3d.md).
