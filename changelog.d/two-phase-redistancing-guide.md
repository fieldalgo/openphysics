# Changed

## English

- `galerkin`: **the level-set page says which redistancing suits which two-phase flow**, with measurements: `interface_preserving` for a rising bubble and for a phase that leaves through an open side, `area_correction=True` for one drop in a closed domain. `interface_preserving` has a weakness that was not known: around a drop near rest under strong surface tension it makes a false flow, 0.2 of the capillary speed at a Laplace number of 400, which a finer mesh makes larger and nothing warns of. `AreaChangeWarning` adds this where it advises that option. The default and all results stay as they are. [Which redistancing for which flow](docs/packages/galerkin/level_set.md#which-redistancing-for-which-flow).

## 한국어

- `galerkin`: **level set 쪽이 어느 2상 유동에 어느 재거리화가 맞는지를** 잰 값과 함께 말합니다. 떠오르는 기포와 열린 쪽으로 나가는 상에는 `interface_preserving`, 닫힌 영역의 방울 하나에는 `area_correction=True`입니다. `interface_preserving`에는 알려지지 않았던 약점이 있습니다. 표면장력이 강한, 정지에 가까운 방울 둘레에 가짜 흐름을 만듭니다. Laplace 수 400에서 모세관 속도의 0.2배이고, 메시를 줄이면 더 커지며, 이를 알리는 경고가 없습니다. `AreaChangeWarning`이 이 선택지를 권할 때 이 약점을 덧붙입니다. 기본값과 모든 결과는 그대로입니다. [어느 유동에 어느 재거리화](packages/galerkin/level_set.md#어느-유동에-어느-재거리화).
