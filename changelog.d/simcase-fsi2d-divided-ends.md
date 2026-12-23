# Fixed

## English

- `simcase`: **a fluid–structure channel whose ends are divided by a wall is judged by its whole flow.** The Reynolds number of `fsi.steady2d` and `fsi.transient2d` (`duct_flow`) counted one opening only, half of what `flow.navier_stokes2d` gives for the same channel, so `W-LAMINAR-LIMIT` could stay silent between Re 2,300 and 4,600. Also, the message of a flow or fluid–structure document that does not converge no longer advises `initial_velocity`, which these documents do not take. [Flow rate and Reynolds number](docs/packages/simcase/fsi2d.md#flow-rate-and-reynolds-number).

## 한국어

- `simcase`: **끝이 벽으로 나뉜 유체–구조 채널을 전체 유량으로 판정합니다.** `fsi.steady2d`와 `fsi.transient2d`의 레이놀즈 수(`duct_flow`)는 구멍 하나만 세어, 같은 채널의 `flow.navier_stokes2d` 값의 절반이었습니다. 그래서 Re 2,300과 4,600 사이에서 `W-LAMINAR-LIMIT`이 나오지 않을 수 있었습니다. 또 수렴하지 않은 유동 문서와 유체–구조 문서의 말은 이 문서들이 받지 않는 `initial_velocity`를 더는 권하지 않습니다. [유량과 레이놀즈 수](packages/simcase/fsi2d.md#유량과-레이놀즈-수).
