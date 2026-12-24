# Added

## English

- `simcase`: **a linear static frame says when its deflections are too large for it.** `mechanics.frame3d` raises `W-SMALL-STRAIN` when equilibrium on the deformed frame changes the largest displacement or the force that moves a support by more than 2.5 % or one member's own deflection by more than 5 %, or when the loads are above the buckling load, sideways buckling included. The time of the check is `timing.wall_time.checks`. Its former test, a rotation above 0.3 rad, is replaced for frames. Before, a cantilever at P L²/(E I) = 2 was 35 % off without a word. Results are unchanged; a frame far from that is not solved again.

## 한국어

- `simcase`: **선형 정적 골조가 처짐이 너무 크면 알립니다.** `mechanics.frame3d`는 변형된 골조의 평형을 풀 때 가장 큰 변위나 지지를 움직이는 힘이 2.5 % 넘게, 또는 한 부재 자신의 처짐이 5 % 넘게 달라지거나, 하중이 (옆 좌굴을 포함한) 좌굴 하중을 넘으면 `W-SMALL-STRAIN`를 냅니다. 골조에서는 회전 0.3 rad을 보던 전의 검사를 대신합니다. 전에는 P L²/(E I) = 2인 외팔보가 말없이 35 % 틀렸습니다. 검사 시간은 `timing.wall_time.checks`입니다. 결과는 그대로이고, 그런 상태와 먼 골조는 다시 풀지 않습니다.
