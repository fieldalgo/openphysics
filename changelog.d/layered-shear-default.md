# Changed

## English

- `galerkin`, `simcase`: **the answers of plates and shells with layers change: without a `shear_correction_factor` they now take their shear stiffness from the equilibrium of the layers, not 5/6 of the layers' summed stiffness.** Sandwich panels came out several times too stiff before: 1 mm of aluminium on 30 mm of foam sagged by 0.109 mm in place of 0.192 mm. The shipped examples move by 4.7 % (`shell_ply_discount_panel`, whose first-ply factor falls from 1.689 to 1.644) and below 1 % (the others with layers). This holds for static, frequency, buckling, large displacement, ply discount and crack band solves. One material through the thickness, and every document that gives a factor, answers as before to the bit; `"shear_correction_factor": 0.8333333333333334` gives the earlier answer. **Some answers get worse:** of 1200 random stacks 25 are further from 3D elasticity than before, 19 thick plates by up to 5 %, and 6 with a core so soft that plate theory fails, whose deflection comes out up to 49 times too large where it was far too small. `W-LAYER-SHEAR` sends those 6 to a 3D document. [What changed and how good it is](docs/packages/simcase/mechanics_laminate.md#soft-cores-the-shear-stiffness-of-the-layers).
- `simcase`: `W-LAYER-SHEAR` no longer names a factor to write. It tells when plate theory itself fails, and when a factor given in the document makes the answer more than 5 % different from the layers' own.
- `galerkin`: buckling loads that crowd within a millionth of each other, as in soft cored plates, are found in seconds. The search took minutes.

## 한국어

- `galerkin`, `simcase`: **층이 있는 판과 셸의 답이 바뀝니다. `shear_correction_factor`가 없으면 이제 전단 강성을 층의 강성을 더한 값의 5/6이 아니라 층의 평형에서 얻습니다.** 전에는 샌드위치판이 몇 배 단단하게 나왔습니다. 폼 30 mm에 알루미늄 1 mm를 댄 판이 0.192 mm가 아니라 0.109 mm 처졌습니다. 배포 예제는 4.7 %(`shell_ply_discount_panel`. 첫 층 파손 배수는 1.689에서 1.644로), 층이 있는 나머지는 1 % 아래로 바뀝니다. 정적, 진동수, 좌굴, 큰 변위, 겹 감소, 균열 띠 풀이가 모두 그렇습니다. 두께 방향으로 한 재료이거나 계수를 준 문서는 답이 비트까지 같고, `"shear_correction_factor": 0.8333333333333334`를 적으면 앞의 답이 나옵니다. **나빠지는 답도 있습니다.** 무작위 적층 1200개 가운데 25개가 전보다 3D 탄성에서 멀어집니다. 19개는 두꺼운 판으로 5 %까지이고, 6개는 심이 너무 물러 판 이론이 맞지 않는 판으로, 훨씬 작게 나오던 처짐이 많게는 49배로 나옵니다. `W-LAYER-SHEAR`가 이 6개를 3D 문서로 보냅니다. [무엇이 바뀌었고 얼마나 맞나](packages/simcase/mechanics_laminate.md#무른-심-층의-전단-강성).
- `simcase`: `W-LAYER-SHEAR`는 이제 적어 넣을 계수를 말하지 않습니다. 판 이론 자체가 맞지 않을 때, 그리고 문서에 준 계수 때문에 답이 층의 것과 5 % 넘게 다를 때 말합니다.
- `galerkin`: 무른 심의 판처럼 좌굴 하중이 백만분의 일 안에 몰려 있어도 몇 초에 찾습니다. 전에는 몇 분이 걸렸습니다.
