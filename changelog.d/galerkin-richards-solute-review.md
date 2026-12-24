# Fixed

## English

- `galerkin`: **Richards solutes: the code review's fixes.**
  - A concentration prescribed for one solute no longer sets every other solute to 0 at that tag.
  - The solute a prescribed-concentration tag takes in is now that tag's `inward_species_rate_per_depth`; it was booked in no public rate.
  - Inflow concentrations accept `integral(t0, t1)` for an exact step mean. The 3-point rule had missed a short pulse inside a step, or counted it several times.
  - Nodes shared by two atmospheric tags weigh each tag's concentration by its own rain. Only tags that bring rain need a concentration.
  - The transverse dispersion ratio is now weighed by the solved gradient, so a vertical column no longer warns.
  - A new measure warns where upwind may underestimate the salt built up under an evaporating surface.
  - `warnings` names a concentration that leaves the range of its supplied values where nothing can raise or lower it, for example central advection at a sharp front.
  - The dispersion sentence gives its direction and the width it adds.

  [Solutes](docs/packages/galerkin/richards_solute.md#results-and-warnings).
- `simcase`: **`flow.richards2d`'s solute block: the review's fixes.**
  - Concentration tables enter with their exact step means.
  - A negative concentration is refused (`E-DOMAIN`).
  - An evaporating name without rain needs no `inflow_concentration`.
  - The new `W-RICHARDS-SOLUTE-RANGE` names an overshoot.
  - `W-RICHARDS-SOLUTE-DISPERSION` gives its direction and width, and also names the evaporating-surface measure.
  - The example no longer warns.

## 한국어

- `galerkin`: **Richards 용질: 코드 검토의 고침.**
  - 한 용질에 지정한 농도가 더는 그 이름에서 다른 모든 용질을 0으로 두지 않습니다.
  - 지정 농도 이름이 받아들이는 용질은 이제 그 이름의 `inward_species_rate_per_depth`입니다. 전에는 어떤 공개 유량에도 들어가지 않았습니다.
  - 유입 농도는 정확한 단계 평균을 위해 `integral(t0, t1)`을 받습니다. 3점 규칙은 단계 안의 짧은 펄스를 놓치거나 여러 번 셌습니다.
  - 두 대기 이름이 함께 쓰는 절점은 각 이름의 농도를 그 이름 자신의 비로 가중합니다. 비를 가져오는 이름만 농도가 필요합니다.
  - 가로 분산 비는 이제 풀린 경사로 가중하므로 수직 기둥이 더는 경고하지 않습니다.
  - 증발하는 표면 아래 쌓인 염을 상류 기법이 작게 잡을 수 있는 곳에 새 척도가 경고합니다.
  - 무엇도 올리거나 내릴 수 없는 곳에서 농도가 주어진 값의 범위를 벗어나면 `warnings`가 밝힙니다. 가파른 전선의 중앙 이류가 그 예입니다.
  - 분산 문장은 방향과 더해지는 넓이를 말합니다.

  [용질](packages/galerkin/richards_solute.md#결과와-경고).
- `simcase`: **`flow.richards2d`의 용질 블록: 검토의 고침.**
  - 농도 표는 정확한 단계 평균으로 들어갑니다.
  - 음의 농도는 거부합니다(`E-DOMAIN`).
  - 비 없이 증발하는 이름은 `inflow_concentration`이 필요 없습니다.
  - 새 `W-RICHARDS-SOLUTE-RANGE`가 넘어섬을 밝힙니다.
  - `W-RICHARDS-SOLUTE-DISPERSION`은 방향과 넓이를 말하며, 증발 표면 척도도 밝힙니다.
  - 예제는 더는 경고하지 않습니다.
