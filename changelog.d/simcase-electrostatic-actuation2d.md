# Added

## English

- `simcase`: **electrostatic actuation documents, `em.electrostatic_actuation2d`.** A JSON document of an elastic electrode over a grounded one gives the voltage it survives first, with the reason: pull-in, or surface ripples that come before the voltage maximum. Per requested voltage it gives the displacement, the electric force, the charge and how strongly errors are amplified there; at or above the limit it gives null and a warning, never a displacement. galerkin's actuation results gain the reaction of the supports. **Registered, not met:** the ripple limit of a layer as thick as the gap was to be within 0.01 of 0.872 of the voltage maximum with 8 element layers; it is 0.851. [Electrostatic actuation documents](docs/packages/simcase/em_electrostatic_actuation2d.md).

## 한국어

- `simcase`: **정전 구동 문서 `em.electrostatic_actuation2d`.** 접지 전극 위의 탄성 전극을 JSON으로 쓰면, 견디는 전압과 그 이유(풀인인지, 전압 최댓값보다 먼저 오는 표면 잔물결인지)를 맨 앞에 냅니다. 요청한 전압마다 변위, 전기력, 전하와 그곳에서 오차가 얼마나 증폭되는지를 냅니다. 한계 이상이면 변위 대신 null과 경고를 냅니다. galerkin의 구동 결과에 지지 반력이 더해졌습니다. **등록, 미충족:** 간극만큼 두꺼운 층의 잔물결 한계는 요소 8층에서 전압 최댓값의 0.872배에서 0.01 안이어야 했지만 0.851배입니다. [정전 구동 문서](packages/simcase/em_electrostatic_actuation2d.md).
