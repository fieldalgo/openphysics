# 전기전도·Joule 발열

[English](../../../../physics/electric-joule.md) | **한국어**

[문서 홈](../index.md)

DC 전기 해석, 전기에서 열로의 단방향 전달, 온도 의존 전도도 반복을 구분합니다. 각각 입력과 수렴 조건이 다르며, 온도 의존 반복이 범용 다중물리 연계 기능을 의미하지는 않습니다.

## 첫 Python 해석 튜토리얼

- [3D 직류 전기전도와 대류 냉각 고체의 줄 발열](../packages/galerkin/electric_steady3d.md)

- [첫 Joule 발열 해석: 전력을 열로 전달하기](../packages/galerkin/joule_tutorial.md)

- [온도 의존 Joule 튜토리얼: 되먹임과 수렴](../packages/galerkin/temperature_joule_tutorial.md)

- [첫 유도 가열 해석: 코일 속의 금속 봉](../packages/galerkin/induction_heating_tutorial.md)

## 실행 경로와 한계

Python 전기 API는 영역 전도도와 명시적 Neumann gauge를 지원합니다. JSON/CLI 문서는 [형식 0.3](../packages/simcase/document_format.md)입니다. 모든 값이 단위를 함께 쓰고, `inward_current_density`와 `inward_heat_flux`는 물체로 들어올 때 양수입니다. `electric.steady2d`, `joule.steady2d`, `joule.temperature2d`의 균질 직사각형과 세 종류 모두의 재료 영역을 받으며 sweep·plot은 지원하지 않고, Studio는 영역 Joule 문서만 실행합니다([Studio](../packages/simcase/electric_joule.md#studio-영역-문서)). 온도 의존 JSON은 `electrical_conductivity`를 지정된 `linear_resistivity` 모델로 주며 임의 Python callback을 실행하지 않고, `iteration.method`가 `"newton"`이 아니면 Picard 반복을 씁니다([문서에서의 Newton 반복](../packages/simcase/electric_joule.md#문서에서의-newton-반복)).

## 모델 문서와 사용 흐름

- [전기전도·Joule heating 문서](../packages/simcase/electric_joule.md)
- [3D 구성 요소의 정상 전기 전도(`electric.steady3d`)](../packages/simcase/electric_steady3d.md): 전도만, 상수 전도도. [다중물리 문서](../packages/simcase/multiphysics_document.md#온도를-따르는-전도도)에서는 전도도가 온도를 따를 수 있고, 그 사슬은 Studio도 실행
- [3D 구성 요소의 정상 Joule 가열(`joule.steady3d`)](../packages/simcase/joule_steady3d.md): J·E를 열로, 상수이거나 온도를 따르는 전도도, Studio에서도 실행
- [3D 구성 요소의 과도 Joule 가열(`joule.transient3d`)](../packages/simcase/joule_transient3d.md): 구간마다 Picard로 σ(T), 전압 창, 헤드리스
- [3D 구성 요소의 열전 냉각기와 발전 소자(`thermoelectric.steady3d`, `thermoelectric.transient3d`)](../packages/simcase/thermoelectric3d.md): 제베크·펠티에·톰슨 효과, 단자 전류, 외부 저항, 계단 전류
- [3D 구성 요소의 유도 가열(`em.induction_heating3d`)](../packages/simcase/em_induction_heating3d.md): 다발 솔레노이드 코일, 3D 와전류 손실을 열원으로, 한 방향, Studio에서도 실행
- [회전체의 유도 가열(`em.induction_heating_axisymmetric`)](../packages/simcase/em_induction_heating_axisymmetric.md): 동축 코일 또는 균일한 축방향 자기장, 한 방향, Studio에서도 실행


## Python 계약과 수식

- [2D 정상 전기전도](../packages/galerkin/electric_steady2d.md)
- [정상 Joule heating](../packages/galerkin/joule_heating.md)
- [온도 의존 정상 Joule heating](../packages/galerkin/temperature_joule_heating.md)
- [3D 열전 냉각과 발전, 정상과 과도(제베크·펠티에·톰슨)](../packages/galerkin/thermoelectric3d.md)
- [3D 정전압 과도 줄 발열](../packages/galerkin/transient_joule_heat3d.md) · [펄스 히터의 열응력](../packages/galerkin/temperature_dependent_heater_3d.md)
- [PCB 전원면 DC 전압강하: sipi.PowerPlane](../packages/sipi/overview.md#전원면-dc-전압강하ir-drop), 위 정상 2D 전도 위에서 계산


## 검증 근거

위 세 Python 계약과 JSON/CLI 계약에 독립 기준해·보존 검사·반복 수용 조건이 기록되어 있습니다. 허용치는 해당 원문을 따릅니다.

[모델 구성](../modeling/index.md) · [결과와 신뢰성](../results/index.md) · [전체 물리 문제](index.md)
