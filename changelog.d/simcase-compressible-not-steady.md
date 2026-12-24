# Added

## English

- `simcase`: **a steady `flow.compressible2d` run says when the flow inside is still changing at `end_time` (`W-NOT-STEADY`), besides the flow at its boundaries.** A subsonic channel that ran for two transits came back with a mass flux 8 to 13 % off without a word. The run now looks at how fast the density still changes at the end, and says how far the pressure and the force on the wall that moved most went in the last transit. The answers do not change. [Page](docs/packages/simcase/compressible_flow2d.md#when-is-it-steady).

## 한국어

- `simcase`: **정상으로 쓰는 `flow.compressible2d` 실행이 `end_time`에 경계의 흐름만이 아니라 내부의 흐름이 아직 변하고 있어도 알립니다(`W-NOT-STEADY`).** 영역을 두 번 지나는 시간만 돈 아음속 유로는 질량 유속이 말없이 8–13 % 틀렸습니다. 이제 실행이 끝에서 밀도가 얼마나 빨리 변하는지 보고, 가장 많이 움직인 벽의 압력과 힘이 마지막 한 번 지나는 동안 얼마나 변했는지 말합니다. 답은 바뀌지 않습니다. [문서](packages/simcase/compressible_flow2d.md#정상에-이르렀는가).
