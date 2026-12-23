# Fixed

## English

- `simcase`: **a 2D flow inlet beside a wall now carries the flow rate it prescribes; results of such documents change.** The wall holds the inlet's corner point at rest, and `flow.stokes2d` and `flow.navier_stokes2d` lost h/(3R) of a pipe's flow and h/(6H) at each wall of a channel (4.2 % at 0.8 mm in a 10 mm pipe). The midpoint velocity of that inlet edge now makes up for it, so the flow is v A to rounding and pressures rise accordingly. A driven lid and other boundaries that move along themselves are unchanged bit for bit. The summary's `prescribed_flow` gives the requested and actual flow rates, and `W-PRESCRIBED-FLOW` warns when they differ by more than 1 % (an inlet of one element). [Shared corners](docs/packages/simcase/flow2d.md#shared-corners-the-order-of-prescribed_velocity-decides).
- `simcase`: **`flow.stokes3d` and `flow.navier_stokes3d` warn when an inlet carries less than it prescribes** (`W-PRESCRIBED-FLOW` above 1 %, both flow rates in the summary's `prescribed_flow`). With the walls written before the inlet, a 1 × 1 mm duct lost 8 to 21 % silently. Solutions are not changed; write the inlet first. [Shared edges](docs/packages/simcase/flow3d.md#shared-edges-the-order-of-prescribed_velocity-decides).

## 한국어

- `simcase`: **벽 옆의 2D 유동 입구가 이제 적은 유량을 그대로 흘립니다. 그런 문서의 결과가 바뀝니다.** 벽이 입구의 모서리 점을 멈춰 두어, `flow.stokes2d`와 `flow.navier_stokes2d`는 관 유량의 h/(3R), 채널은 벽마다 h/(6H)를 잃었습니다(지름 10 mm 관의 0.8 mm 요소에서 4.2 %). 이제 그 입구 변의 중점 속도가 이를 메워 유량이 반올림 안에서 v A이고, 압력도 그만큼 커집니다. 뚜껑 구동처럼 자기 방향으로만 움직이는 경계는 비트까지 전과 같습니다. 요약의 `prescribed_flow`가 요청 유량과 실제 유량을 적고, 1 % 넘게 다르면(입구가 요소 하나) `W-PRESCRIBED-FLOW`가 경고합니다. [공유 모서리](packages/simcase/flow2d.md#공유-모서리-prescribed_velocity의-순서가-정함).
- `simcase`: **`flow.stokes3d`와 `flow.navier_stokes3d`는 입구의 유량이 적은 값보다 작으면 경고합니다**(1 % 넘으면 `W-PRESCRIBED-FLOW`, 두 유량은 요약의 `prescribed_flow`). 벽을 입구보다 먼저 적으면 1 × 1 mm 덕트가 유량의 8~21 %를 말없이 잃었습니다. 답은 바뀌지 않으니 입구를 먼저 적으세요. [공유 모서리](packages/simcase/flow3d.md#공유-모서리-prescribed_velocity의-순서가-정함).
