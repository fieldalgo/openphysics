# Added

## English

- `simcase`: **transient heat documents warn when a temperature leaves the range conduction allows (`W-TRANSIENT-OVERSHOOT`).** With a step too short for heat to cross an element, a slab at 300 K heated to 400 K at one side showed 262 K without notice. `thermal.transient2d` and `thermal.transient3d` now report the instant and the temperature when a body without a heat sink falls below every initial, prescribed and ambient temperature, or one without a heat source rises above them. The solutions do not change. [Page](docs/packages/simcase/thermal_transient2d.md#boundary-samples-and-initial-agreement).

## 한국어

- `simcase`: **과도 열 문서가 열전도로 나올 수 없는 온도를 경고합니다(`W-TRANSIENT-OVERSHOOT`).** 한 단계 동안 열이 요소 하나를 지나지 못하면, 300 K인 판의 한 변을 400 K로 데우는데도 262 K가 아무 말 없이 나왔습니다. 이제 `thermal.transient2d`와 `thermal.transient3d`는 열을 빼는 것이 없는 물체가 모든 시작·지정·주위 온도보다 낮아지거나 열원이 없는 물체가 그보다 높아지면 그 시각과 온도를 알립니다. 해는 바뀌지 않습니다. [문서](packages/simcase/thermal_transient2d.md#경계-표본과-초기-일치).
