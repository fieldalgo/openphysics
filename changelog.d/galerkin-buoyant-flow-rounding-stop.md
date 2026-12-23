# Fixed

## English

- `galerkin`: **the buoyant flow engines' rounding floor no longer ends a falling Newton iteration.** In `galerkin.buoyant_flow` and `galerkin.transient_buoyant_flow`, the floored residual could reach the tolerance while Newton was still falling fast in the rows' own scale, and it stopped there. Newton now converges when its own-scale residual reaches the tolerance, and stops at rounding only when the floored residual is there and the own one has stalled (it falls by less than half in an iteration) or no iteration is left. The decision is the private `galerkin._rounding_floor.rounding_stop`, and the results say which stop it was (`stopped_at_rounding`). For an air square at 300 K and Ra 1e5, the velocity's difference from the same case at 0 K drops from 2.1e-6 to 2.3e-8 at 1e-6 K, from 1.1e-3 to 2.0e-6 at 1e-8 K and from 5.2e-2 to 2.4e-5 at 1e-9 K. Normal cases are bit-identical. [Buoyant flow in 2D](docs/packages/galerkin/buoyant_flow.md).

## 한국어

- `galerkin`: **부력 유동 엔진의 반올림 하한이 떨어지는 Newton 반복을 더는 끝내지 않습니다.** `galerkin.buoyant_flow`와 `galerkin.transient_buoyant_flow`에서는 하한을 둔 잔차가 허용 오차에 이르면, 행 자신의 척도로는 Newton이 아직 빠르게 떨어지고 있어도 거기서 멈췄습니다. 이제 Newton은 자신의 척도로 잰 잔차가 허용 오차에 이르면 수렴하고, 하한을 둔 잔차가 거기 있으면서 자신의 잔차가 멈췄거나(한 반복에 절반도 줄지 않음) 남은 반복이 없을 때만 반올림에서 멈춥니다. 판정은 비공개 `galerkin._rounding_floor.rounding_stop`이 하며, 결과가 어느 쪽으로 멈췄는지 알립니다(`stopped_at_rounding`). 300 K, Ra 1e5의 공기 정사각형에서 0 K의 같은 경우와의 속도 차이는 1e-6 K에서 2.1e-6이 2.3e-8로, 1e-8 K에서 1.1e-3이 2.0e-6으로, 1e-9 K에서 5.2e-2가 2.4e-5로 줄었습니다. 보통의 경우는 비트 단위로 같습니다. [2D 부력 유동](packages/galerkin/buoyant_flow.md).
