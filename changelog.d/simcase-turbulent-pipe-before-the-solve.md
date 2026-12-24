# Changed

## English

- `simcase` `flow.navier_stokes2d`: **a pipe or channel above the laminar limit is named before the solve.** `W-LAMINAR-LIMIT` came after a converged solve only: water at 1.5 m/s in a 25 mm pipe (Re 37,350) passed `simcase validate` without a word, ran for 70 s and ended with the advice to lower the velocity. Reading such a document now warns when a uniform velocity is given at an end, and an iteration that stops there says that the flow is turbulent and that a friction-factor formula gives the pressure loss. Results do not change. [Reynolds number of a pipe or channel](docs/packages/simcase/flow2d.md#reynolds-number-of-a-pipe-or-channel).

## 한국어

- `simcase` `flow.navier_stokes2d`: **층류 한계를 넘는 관과 채널을 풀기 전에 말합니다.** `W-LAMINAR-LIMIT`은 수렴한 뒤에만 나왔습니다. 25 mm 관의 물 1.5 m/s(Re 37,350)는 `simcase validate`를 말없이 지나, 70초를 돌고 속도를 낮추라는 말로 끝났습니다. 이제 한쪽 끝에 고른 속도를 준 문서는 읽을 때 경고하고, 반복이 멈추면 흐름이 난류이며 압력 손실은 마찰 계수 식으로 구하라고 말합니다. 결과는 바뀌지 않습니다. [관이나 채널의 레이놀즈 수](packages/simcase/flow2d.md).
