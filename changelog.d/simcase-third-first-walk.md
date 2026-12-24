# Added

## English

- `simcase` `flow.stokes2d` and `flow.navier_stokes2d`: **the new warning `W-SHALLOW-DEPTH`** says that `depth` brings no friction of a floor and a ceiling, and by about how much the pressure loss would grow. A microchannel drawn from above gave an eighteenth of the real pressure without a word. Results do not change. The example `flow_channel_post` is 40 mm deep in place of 1 mm. [A shallow channel](docs/packages/simcase/flow2d.md#a-shallow-channel-the-floor-and-the-ceiling-are-not-in-2d).
- `simcase`: the example `em_electrostatics_board_trace` and how to get [the impedance of a trace](docs/packages/simcase/em_electrostatics2d.md#example-the-impedance-of-a-circuit-board-trace) from two runs; the example `thermoviscous_muffler` and why [a round muffler](docs/packages/simcase/acoustics_thermoviscous2d.md#a-muffler-draw-a-round-pipe-as-axisymmetric) is drawn axisymmetric.
- `simcase` `em.electrostatics2d`: the report says when one conductor name holds several separate borders. A shape's name where a boundary is asked for is answered with the selection to write, in the flow documents too.
- `simcase`: an output folder that exists is no longer called "thermal output", and the refusal names `-o`.

## 한국어

- `simcase` `flow.stokes2d`와 `flow.navier_stokes2d`: **새 경고 `W-SHALLOW-DEPTH`**는 `depth`를 적어도 바닥과 천장의 마찰이 들어가지 않는다는 것과, 압력 손실이 몇 배쯤 커질지를 말합니다. 위에서 보고 그린 미세 통로가 실제의 18분의 1인 압력을 말없이 냈습니다. 결과는 바뀌지 않습니다. 예제 `flow_channel_post`의 깊이는 1 mm에서 40 mm가 되었습니다. [얕은 통로](packages/simcase/flow2d.md#얕은-통로-2d에는-바닥과-천장이-없습니다).
- `simcase`: 예제 `em_electrostatics_board_trace`와, 두 번 실행해 [배선의 임피던스](packages/simcase/em_electrostatics2d.md#예제-회로-기판-배선의-임피던스)를 구하는 법. 예제 `thermoviscous_muffler`와, [둥근 소음기](packages/simcase/acoustics_thermoviscous2d.md#소음기-둥근-관은-축대칭으로-그리십시오)를 축대칭으로 그려야 하는 까닭.
- `simcase` `em.electrostatics2d`: 도체 이름 하나가 떨어진 테두리 여럿을 잡고 있으면 실행이 알립니다. 경계를 적을 자리에 도형의 이름을 적으면, 유동 문서에서도, 무엇이라고 쓸지 알려 줍니다.
- `simcase`: 이미 있는 출력 폴더를 더는 "thermal output"이라고 부르지 않으며, 거부가 `-o`를 알려 줍니다.
