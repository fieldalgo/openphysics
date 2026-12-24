# Added

## English

- `simcase`: **transient porous-media documents say when their time steps make the answer wrong** (`flow.darcy_transient2d`, `mechanics.poroelasticity2d`). Of 280 random documents 170 were off by more than 5 % at some instant without a word. `W-TIME-STEP` tells steps that are too long, says whether only the early times are off, and names a step; `W-TRANSIENT-OVERSHOOT` tells a step too short for the elements on a drained face, and names the shortest one. Nothing is solved again, and the results do not change. [Warnings on the steps](docs/packages/simcase/porous2d.md#warnings-on-the-steps).

## 한국어

- `simcase`: **과도 다공성 매질 문서가 시간 걸음 때문에 답이 틀리면 알립니다**(`flow.darcy_transient2d`, `mechanics.poroelasticity2d`). 무작위 문서 280개 중 170개가 어느 시각에서 5 % 넘게 틀리고도 아무 말이 없었습니다. `W-TIME-STEP`은 너무 긴 걸음을 알리고, 초기만 틀렸는지와 권하는 걸음을 적습니다. `W-TRANSIENT-OVERSHOOT`는 배수면의 요소에 비해 너무 짧은 걸음을 알리고, 가장 짧은 걸음을 적습니다. 다시 풀지 않으며 결과는 바뀌지 않습니다. [걸음의 경고](packages/simcase/porous2d.md#걸음의-경고).
