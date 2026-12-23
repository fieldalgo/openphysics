# Added

## English

- `simcase`: **electrostatic actuation documents, `em.electrostatic_actuation2d`.** A JSON document of an elastic electrode over a grounded one gives the voltage it survives first, with the reason: pull-in, or surface ripples that come before the voltage maximum. Per requested voltage it gives the displacement, the electric force, the charge and how strongly errors are amplified there; at or above the limit it gives null and a warning, never a displacement. galerkin's actuation results gain the reaction of the supports. A soft solid with sharp corners gets a warning, `W-ACTUATION-CORNERS`: its limit may not converge with the mesh. With `mode_count` and a density it also gives the natural frequencies at each voltage, with the voltage held. Ripples shorter than the mesh resolves are judged point by point, and the limit of all mesh motions is given next to the usable one. [Electrostatic actuation documents](docs/packages/simcase/em_electrostatic_actuation2d.md).

## 한국어

- `simcase`: **정전 구동 문서 `em.electrostatic_actuation2d`.** 접지 전극 위의 탄성 전극을 JSON으로 쓰면, 견디는 전압과 그 이유(풀인인지, 전압 최댓값보다 먼저 오는 표면 잔물결인지)를 맨 앞에 냅니다. 요청한 전압마다 변위, 전기력, 전하와 그곳에서 오차가 얼마나 증폭되는지를 냅니다. 한계 이상이면 변위 대신 null과 경고를 냅니다. galerkin의 구동 결과에 지지 반력이 더해졌습니다. 날카로운 모서리가 있는 무른 고체는 한계가 메시를 따라 수렴하지 않을 수 있어 `W-ACTUATION-CORNERS`로 경고합니다. `mode_count`와 밀도를 적으면 전압을 붙잡은 채 전압마다 고유진동수도 냅니다. 메시가 풀지 못할 만큼 짧은 잔물결은 표면 점마다 판정하고, 메시의 모든 운동으로 구한 한계도 함께 냅니다. [정전 구동 문서](packages/simcase/em_electrostatic_actuation2d.md).
