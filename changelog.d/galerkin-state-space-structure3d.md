# Added

## English

- `galerkin`: **`galerkin.structural_state_space3d.reduce_structure_3d`, a vibrating 3D part as a small state-space model, and `join_state_space`, which joins several.** Rigid interfaces take forces and moments and give displacements and rotations by name; tractions, body forces and point displacements can be added. Time histories are stepped exactly, and an error estimate is measured against full solves. [State-space models of structures](docs/packages/galerkin/structural_state_space3d.md).
- `galerkin`: very slender parts give accurate state-space models: the stiffness acts on the differences between nodes. For a strip of 4 m × 40 mm × 1 mm the error of the static motion falls from 2.3 % to 0.035 %, and that of the response from 51 % to 0.7 %. The lowest resonance is always among the frequencies at which the error is estimated; for stiff bodies on soft supports the estimate was up to 75,000 times too small without it. For such bodies and very slender ones it can now be far too large. An estimate above 10 is refused: rounding has taken over. A model without damping is checked at its resonances with a trial damping ratio of 2 %.
- `galerkin`: `reduce_structure_3d` warns when linear tetrahedra make a static answer too stiff by an estimate of 10 % or more (before 20 %) and says how much; the estimate is too low.

## 한국어

- `galerkin`: **진동하는 3D 부품을 작은 상태 공간 모델로 줄이는 `galerkin.structural_state_space3d.reduce_structure_3d`와 여러 모델을 잇는 `join_state_space`.** 강체 경계면은 이름으로 힘과 모멘트를 받고 변위와 회전을 줍니다. 면력, 체적력, 점 변위도 더할 수 있습니다. 시간 이력은 정확히 적분하고, 오차 추정은 전체 문제의 해와 비교해 잽니다. [구조물의 상태 공간 모델](packages/galerkin/structural_state_space3d.md).
- `galerkin`: 아주 가늘고 긴 부품의 상태 공간 모델이 정확해졌습니다. 강성이 절점 사이의 차이에 작용합니다. 4 m × 40 mm × 1 mm 띠에서 정적 변위의 오차가 2.3 %에서 0.035 %로, 응답의 오차가 51 %에서 0.7 %로 줄었습니다. 오차를 추정하는 진동수에는 가장 낮은 공진이 언제나 들어갑니다. 이것이 없으면 무른 지지 위의 단단한 물체에서 추정이 최대 75,000배 작았습니다. 그런 물체와 아주 가는 물체에서는 이제 추정이 지나치게 클 수 있습니다. 추정이 10을 넘으면 반올림이 지배하는 것이므로 거부합니다. 감쇠가 없는 모델은 시험용 감쇠비 2 %로 공진에서 검사합니다.
- `galerkin`: `reduce_structure_3d`는 1차 사면체의 정적 응답의 뻣뻣함 추정이 10 % 이상일 때(전에는 20 %) 경고하고 얼마나 뻣뻣한지 알려 줍니다. 추정은 실제보다 작습니다.
