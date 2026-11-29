# Fixed

## English

- meshloom: **a thin gap between facets ends at once in a named error** instead of refining to the point cap point by point (up to hours). Two facets parallel in doubles with no common point, or an input edge that does not touch a facet it runs close to (meeting it at 60 degrees or more), are checked before refinement; when the estimate (2 A / (5.2 d²), or 7.6 L / d) exceeds the cap, `RefineError` ("thin gap: …") names the two parts, the gap and the estimate. Meshes that finished before are unchanged. Studio's two boxes 6e-8 apart now end at once with that message. [meshloom limits](docs/packages/meshloom/overview.md#limits).

## 한국어

- meshloom: **facet 사이의 얇은 틈은 이름 있는 오류로 곧바로 끝납니다.** 전에는 점을 하나씩 넣어 점 상한까지(몇 시간까지) 세분화했습니다. doubles에서 평행하고 공유하는 점이 없는 두 facet, 그리고 닿지 않은 facet 가까이(60° 이상으로) 지나는 입력 변을 세분화 전에 검사합니다. 어림(2 A / (5.2 d²) 또는 7.6 L / d)이 상한을 넘으면 `RefineError`("thin gap: …")가 두 부분, 간격, 어림을 댑니다. 전에 끝나던 메시는 그대로입니다. Studio에서 6e-8 떨어진 상자 둘도 이제 그 메시지로 곧바로 끝납니다. [meshloom 한계](packages/meshloom/overview.md#한계).
