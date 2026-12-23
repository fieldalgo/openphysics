# Changed

## English

- `galerkin`: **natural frequencies of slender solids.** `solve_structural_modes_3d` and `solve_prestressed_modes_3d` accept bars up to about 1000 times longer than thick, which they refused or, with prestress, failed to finish. Both results have a new field `relative_rounding_estimate`, how far rounding can move each frequency: `FrequencyRoundingWarning` above 1 %, a refusal above 10 % that names a mechanism or a body too slender. Prestressed modes now refuse a load within about 1e-10 of the buckling load, where they returned a wrong frequency. **`relative_residual` is now relative to the nodal forces |K||u| and has other, smaller values**, also in the `relative_residual` and `maximum_relative_residual` of simcase's `mechanics.modes3d` results; frequencies and shapes do not change. [Slender bodies](docs/packages/galerkin/structural_modes3d.md#slender-bodies).

## 한국어

- `galerkin`: **가는 고체의 고유진동수.** `solve_structural_modes_3d`와 `solve_prestressed_modes_3d`가 길이가 두께의 약 1000배인 봉까지 받습니다. 전에는 거부하거나, 초기 응력 해석에서는 끝나지 않았습니다. 두 결과에 반올림 오차가 각 진동수를 얼마나 바꿀 수 있는지 알리는 `relative_rounding_estimate`가 생겼습니다. 1 %를 넘으면 `FrequencyRoundingWarning`, 10 %를 넘으면 기구이거나 너무 가는 물체라고 밝히며 거부합니다. 초기 응력 모드는 좌굴 하중에서 약 1e-10 이내인 하중을 이제 거부합니다. 전에는 틀린 진동수를 돌려주었습니다. **`relative_residual`은 이제 절점력 |K||u|에 대한 값이어서 전보다 작습니다.** simcase `mechanics.modes3d` 결과의 `relative_residual`과 `maximum_relative_residual`도 바뀝니다. 진동수와 모드 형상은 그대로입니다. [가는 물체](packages/galerkin/structural_modes3d.md#가는-물체).
