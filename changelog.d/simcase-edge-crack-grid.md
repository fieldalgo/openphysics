# Fixed

## English

- `simcase`: **an edge crack on a grid too coarse for its K_I is told.** `edge_crack` of `mechanics.elasticity2d` gave a K_I up to 54 % too low without a word. The run now estimates the errors of K_I and K_II, for any load, and warns with `W-CRACK-GRID`, naming a grid that should bring both below 5 %. On 470 new documents with nine loads none of the 308 more than 5 % off passed. `galerkin.fracture.crack_tip_error_estimate` gives the estimate for any 2D crack-tip mesh. Loads that make the crack faces overlap, at the tip (K_I < 0) or only near the mouth, are told too, with `W-CRACK-FACES-OVERLAP`. The numbers are unchanged. [Edge crack](docs/packages/simcase/mechanics2d.md#edge-crack-and-crack-tip-values).
- `simcase` docs: the fatigue page says that the time steps of the solve make the life of a cooled body too long, by how much and how to check. [Fatigue life](docs/packages/simcase/fatigue_life.md#limitations).

## 한국어

- `simcase`: **격자가 K_I에 비해 너무 성긴 모서리 균열을 알립니다.** `mechanics.elasticity2d`의 `edge_crack`은 K_I을 말없이 최대 54 % 낮게 주었습니다. 이제 실행이 어떤 하중에서든 K_I과 K_II의 오차를 어림해 `W-CRACK-GRID`로 경고하고, 둘 다 5 % 아래로 내려갈 것으로 보이는 격자를 적습니다. 하중 아홉 가지의 새 문서 470개에서 5 % 넘게 틀린 308개를 하나도 지나치지 않았습니다. 2D 균열 끝 메시에서는 `galerkin.fracture.crack_tip_error_estimate`로 같은 어림을 얻습니다. 균열면이 끝에서(K_I < 0) 또는 입구 쪽에서만 겹치는 하중도 `W-CRACK-FACES-OVERLAP`으로 알립니다. 값은 그대로입니다. [가장자리 균열](packages/simcase/mechanics2d.md#가장자리-균열과-균열-끝-값).
- `simcase` 문서: 피로 문서에 풀이의 시간 간격 때문에 식는 몸의 수명이 길게 나온다는 것과 그 크기, 확인하는 방법을 적었습니다. [피로 수명](packages/simcase/fatigue_life.md#한계).
