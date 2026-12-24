# Added

## English

- `simcase`: **a linear static frame says when its deflections are too large for it.** `mechanics.frame3d` raises `W-FRAME-LARGE-DISPLACEMENT` when equilibrium on the deformed frame changes the largest displacement by more than 2.5 %, or when the loads are above the buckling load. Before, a cantilever at P L²/(E I) = 2 was 35 % off without a word. Results are unchanged; a frame far from that is not solved again.

## 한국어

- `simcase`: **선형 정적 골조가 처짐이 너무 크면 알립니다.** `mechanics.frame3d`는 변형된 골조의 평형을 풀 때 가장 큰 변위가 2.5 % 넘게 달라지거나 하중이 좌굴 하중을 넘으면 `W-FRAME-LARGE-DISPLACEMENT`를 냅니다. 전에는 P L²/(E I) = 2인 외팔보가 말없이 35 % 틀렸습니다. 결과는 그대로이고, 그런 상태와 먼 골조는 다시 풀지 않습니다.
