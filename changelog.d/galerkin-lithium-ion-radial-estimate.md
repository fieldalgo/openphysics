# Added

## English

- `galerkin`: `galerkin.lithium_ion.solve_constant_current_discharge` estimates the error that the particles' radial mesh gives (`radial_error_estimate=True`, the default): an auxiliary particle on twice the radial elements at every electrode node, driven by the computed surface flux and never changing the solution, gives the largest error of the particle concentration at the surface and inside per electrode (`radial_concentration_error_estimate`) and of the cell voltage (`radial_voltage_error_estimate`); a voltage estimate above 1 mV warns (`RadialMeshWarning`). On the judging cases the concentration estimate is 0.86–1.00 of the true error; the registered selection rule chose no candidate (too few judged cases below 0.5 mV), so this candidate is implemented post hoc; the criteria not met are on the page. [Lithium-ion cell](docs/packages/galerkin/lithium_ion.md#radial-estimate).

## 한국어

- `galerkin`: `galerkin.lithium_ion.solve_constant_current_discharge`는 입자의 반지름 방향 메시가 주는 오차를 추정합니다(`radial_error_estimate=True`, 기본값): 전극 절점마다 반지름 방향 요소가 두 배인 보조 입자를 계산된 표면 유속으로 구동하며(해는 바꾸지 않음), 전극마다 표면과 내부의 입자 농도(`radial_concentration_error_estimate`)와 전지 전압(`radial_voltage_error_estimate`)의 가장 큰 오차를 줍니다. 전압 추정이 1 mV를 넘으면 경고합니다(`RadialMeshWarning`). 판정 경우에서 농도 추정은 참 오차의 0.86–1.00입니다. 등록된 선택 규칙은 어떤 후보도 고르지 않았으므로(0.5 mV 아래 판정 경우가 너무 적음) 이 후보는 사후에 구현했으며, 충족하지 못한 기준은 페이지에 있습니다. [리튬 이온 전지](packages/galerkin/lithium_ion.md#반지름-방향-추정).
