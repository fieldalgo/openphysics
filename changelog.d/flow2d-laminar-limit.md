# Added

## English

- `simcase`: **`flow.navier_stokes2d` gives the Reynolds number of a pipe, annulus or plane channel and warns above 2300** (`W-LAMINAR-LIMIT`; `duct_flow` in the summary, a line in the log, and rows in Studio's results). The solve is laminar only and converged silently at Re 9545, where its pressure loss is less than half of a real pipe's. Nothing is refused and no solution changes. `physmat` registers `hydraulic_diameter` and `reynolds_number`. [Reynolds number](docs/packages/simcase/flow2d.md#reynolds-number-of-a-pipe-or-channel).

## 한국어

- `simcase`: **`flow.navier_stokes2d`가 관, 환형관, 평면 채널의 레이놀즈 수를 적고 2300을 넘으면 경고합니다**(`W-LAMINAR-LIMIT`. 요약의 `duct_flow`, 로그 한 줄, Studio 결과의 줄). 층류만 푸는 풀이가 Re 9545에서도 조용히 수렴했고, 그 압력 손실은 실제 관의 절반이 안 됩니다. 아무것도 거부하지 않고 답도 바뀌지 않습니다. `physmat`에 `hydraulic_diameter`와 `reynolds_number`를 등록했습니다. [레이놀즈 수](packages/simcase/flow2d.md#관과-채널의-레이놀즈-수).
