# Fixed

## English

- `meshine`: the early refusal of a region too narrow for `max_points` replaces the cap's own error only. An input that would have ended at `max_rounds`, or at points the triangulation cannot separate, such as a 1 x 1e-5 slab at (1000, 1000), is told so again. [Safeguards](docs/packages/meshine/overview.md#safeguards).

## 한국어

- `meshine`: `max_points`로 채울 수 없을 만큼 좁은 영역의 이른 거절은 상한 자신의 오류만 대신합니다. `max_rounds`에서 끝나거나 삼각분할이 구분하지 못하는 점에서 끝났을 입력(예: (1000, 1000)에 놓인 1 x 1e-5 판)은 다시 그 오류를 냅니다. [안전장치](packages/meshine/overview.md#안전장치).
