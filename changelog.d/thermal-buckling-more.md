# Added

## English

- `W-THERMAL-BUCKLING` also comes from `mechanics.transient_thermoelastic3d` and from a transient multiphysics study, with the time at which a thin part buckles, whether the fields of that time are kept or not. The time nearest to buckling is checked first and mostly settles the others. See [Buckling of a thin part](docs/packages/simcase/mechanics_thermoelastic3d.md#buckling-of-a-thin-part).
- `mechanics.plate2d` and `mechanics.shell3d` warn with `W-THERMAL-BUCKLING` when `temperature_change` or `temperature_gradient` buckles the laminate; before, a clamped plate stayed flat without a word. See [A temperature that buckles](docs/packages/simcase/mechanics_shell.md#a-temperature-that-buckles).
- Where the buckling of a heated part cannot be checked, a tube, a box, a channel or an angle is estimated by its cross section and no longer as a strip of its wall, so that a safe tube is not reported. Results are unchanged, bit for bit.

## 한국어

- `W-THERMAL-BUCKLING`이 `mechanics.transient_thermoelastic3d`와 다중물리 문서의 과도 연구에서도 나오며, 얇은 부품이 좌굴하는 시각을 적습니다. 그 시각의 장을 남겼는지와 상관없습니다. 좌굴에 가장 가까운 시각을 먼저 검사하면 대개 나머지가 정해집니다. [얇은 부품의 좌굴](packages/simcase/mechanics_thermoelastic3d.md#얇은-부품의-좌굴)을 보십시오.
- `mechanics.plate2d`와 `mechanics.shell3d`는 `temperature_change`나 `temperature_gradient`가 적층을 좌굴시키면 `W-THERMAL-BUCKLING`을 냅니다. 전에는 네 변을 잡은 판이 아무 말 없이 평평했습니다. [좌굴시키는 온도](packages/simcase/mechanics_shell.md#좌굴시키는-온도)를 보십시오.
- 더워진 부품의 좌굴을 검사할 수 없을 때, 관, 상자, ㄷ자, ㄱ자는 벽을 띠로 보지 않고 그 단면으로 어림합니다. 그래서 안전한 관을 알리지 않습니다. 결과는 비트까지 같습니다.
