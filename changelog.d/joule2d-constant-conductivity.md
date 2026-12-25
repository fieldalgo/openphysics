# Fixed

## English

- `galerkin`: 2D Joule heating with a conductivity model that does not change between two temperatures (a temperature coefficient of 0, a constant stretch of a table) takes 2 Picard iterations; it took 23 at a relaxation factor of 0.5 and 143 at 0.1 on the test bar. The result is the same bit for bit, and so are the results and iterations of a conductivity that changes. [Temperature-dependent Joule heating](docs/packages/galerkin/temperature_joule_heating.md).

## 한국어

- `galerkin`: 두 온도에서 값이 같은 전도율 모델(온도 계수 0, 표의 일정한 구간)을 쓴 2D 줄 발열이 Picard 2번에 끝납니다. 시험 막대에서 완화 계수 0.5에서는 23번, 0.1에서는 143번이 걸렸습니다. 결과는 비트까지 같고, 전도율이 바뀌는 경우의 결과와 반복도 그대로입니다. [온도 의존 줄 발열](packages/galerkin/temperature_joule_heating.md).
