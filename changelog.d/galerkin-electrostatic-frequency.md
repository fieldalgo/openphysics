# Added

## English

- `galerkin`: **natural frequencies of an electrostatically actuated solid** (`electrostatic_actuation.solve_electrostatic_actuation_modes_2d`). Small vibration about the static state at each voltage, with the voltage held: the electric force softens the solid, stretching stiffens it, and the lowest frequency reaches zero at pull-in. The shift of a clamped beam agrees with the beam equation within 0.02 % up to 0.999 of pull-in. Modes that only move single elements of the mesh are flagged, a fixed charge is refused by name. No damping, no dynamic pull-in, 2D only. [Natural frequencies](docs/packages/galerkin/electrostatic_actuation.md#natural-frequencies).

## 한국어

- `galerkin`: **정전 구동 고체의 고유진동수**(`electrostatic_actuation.solve_electrostatic_actuation_modes_2d`). 전압을 붙잡은 채 전압마다 정적 상태 주위의 작은 진동을 풉니다. 전기력은 고체를 무르게, 늘어남은 뻣뻣하게 하고, 가장 낮은 진동수는 풀인에서 0이 됩니다. 고정 보의 진동수 이동은 풀인의 0.999배까지 보 방정식과 0.02 % 안에서 맞습니다. 메시의 요소 하나만 움직이는 모드는 알리고, 전하 고정은 이름으로 거부합니다. 감쇠와 동적 풀인은 없고 2D만 됩니다. [고유진동수](packages/galerkin/electrostatic_actuation.md#고유진동수).
