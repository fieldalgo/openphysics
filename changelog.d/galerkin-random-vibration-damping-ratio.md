# Changed

## English

- `galerkin`: **`solve_random_vibration_3d` warns at a `modal_damping_ratio` of 1 or more.** The ratio is a fraction of critical damping, and `2` for 2 % ran silently at 200 %. The result is unchanged. A `mechanics.random_vibration3d` document still refuses such a ratio, and now names the Rayleigh coefficients and the engine for an overdamped mode. [Random vibration](docs/packages/galerkin/random_vibration3d.md).

## 한국어

- `galerkin`: **`solve_random_vibration_3d`가 1 이상인 `modal_damping_ratio`에 경고합니다.** 이 값은 임계 감쇠에 대한 비인데, 2 %를 `2`로 적으면 200 %로 말없이 풀렸습니다. 결과는 바뀌지 않습니다. `mechanics.random_vibration3d` 문서는 전처럼 거부하며, 과감쇠 모드라면 Rayleigh 계수나 엔진을 쓰라고 이제 알려 줍니다. [무작위 진동](packages/galerkin/random_vibration3d.md).
