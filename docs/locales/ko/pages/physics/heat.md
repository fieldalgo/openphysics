# 열전도

[English](../../../../physics/heat.md) | **한국어**

[문서 홈](../index.md)

정상·과도 열전도를 고른 뒤 직사각형 또는 재료 영역 형상을 선택합니다. 경계 부호, Kelvin 온도, 시간 표본과 단위 깊이당 물리량이 모델 계약의 일부입니다.

## 첫 Python 해석 튜토리얼

- [첫 열전도 해석: 온도가 다른 두 면 사이의 슬래브](../packages/galerkin/thermal_tutorial.md)

- [과도 열전도 튜토리얼: 입력 에너지는 어디에 저장될까?](../packages/galerkin/transient_tutorial.md)

- [첫 냉각 해석: 공기 채널 속의 칩](../packages/galerkin/conjugate_heat_tutorial.md)
- [첫 3D 열 문서: 냉각판 위의 칩](../packages/simcase/thermal_steady3d_tutorial.md)
- [시간에 따른 첫 3D 열 문서: 데워지는 칩](../packages/simcase/thermal_transient3d_tutorial.md)
- [첫 3D 줄 발열 문서: 232 A가 흐르는 구리 띠](../packages/simcase/joule3d_tutorial.md)
- [첫 단위 셀: 구리 비아가 있는 회로 기판](../packages/simcase/homogenization_tutorial.md)
- [첫 응고 해석: 차가운 벽에서 자라는 얼음](../packages/galerkin/phase_change_tutorial.md)

## 실행 경로와 한계

Python과 JSON/CLI는 직사각형·영역 모델을 지원하고, Studio는 직사각형 모델과 [영역 한도](../packages/simcase/thermal_studio.md#영역-문서) 안의 영역 모델을 지원합니다. 2D 과도 열전도의 flux/Robin 변은 Python에서 상수·공간 변화·시간 의존 값으로, JSON/CLI에서는 상수로 지원하며(Studio 제외) restart는 없습니다. Studio의 3D 보기는 정상·과도 열전도를 실행하며, 과도에서는 상수 열유속과 대류를 받습니다. 후속 역학 해석은 아래의 명시적 연계 경로를 사용하세요.

## 모델 문서와 사용 흐름

- [직사각형의 headless 정상 열전도](../packages/simcase/thermal_steady2d.md)
- [정상 외향 열유속·대류 문서](../packages/simcase/thermal_steady_boundary2d.md)
- [직사각형의 headless 과도 열전도](../packages/simcase/thermal_transient2d.md)
- [재료 영역이 있는 열전도 문서](../packages/simcase/thermal_regions2d.md)
- [3D 구성 요소의 정상 열(`thermal.steady3d`)](../packages/simcase/thermal_steady3d.md)
- [열 문서의 온도 의존 열전도도(`temperature_table`)](../packages/simcase/thermal_conductivity_table.md)
- [열 문서의 면 사이 복사 교환(`enclosure_radiation`)](../packages/simcase/thermal_enclosure_radiation.md)
- [3D 구성 요소의 과도 열(`thermal.transient3d`)](../packages/simcase/thermal_transient3d.md)
- [주기 단위 셀의 유효 열전도도(`thermal.homogenization2d`, `thermal.homogenization3d`)](../packages/simcase/homogenization.md)
- [층류 유동 속 공액 열전달(`thermal.conjugate2d`, `thermal.conjugate3d`)](../packages/simcase/conjugate_heat.md)
- [2D 문서의 자연 대류(`thermal.buoyant2d`)](../packages/simcase/buoyant_flow.md)
- [3D 문서의 자연 대류(`thermal.buoyant3d`)](../packages/simcase/buoyant_flow3d.md)
- [2D 문서의 시간에 따른 자연 대류(`thermal.transient_buoyant2d`)](../packages/simcase/transient_buoyant_flow.md)
- [온도 차이가 큰 기체의 자연 대류(`thermal.low_mach_buoyant2d`)](../packages/simcase/low_mach_buoyant_flow.md)
- [문서로 만드는 상태 공간 모델(`thermal.state_space3d`)](../packages/simcase/state_space3d.md)
- [튜토리얼: 셀 하나의 유효 물성과 층판 이론 비교](../packages/galerkin/unit_cell_tutorial.md)
- [다중물리 문서: 광 모드와 결합한 정상 상태 열](../packages/simcase/multiphysics_document.md)
- [손계산으로 확인하는 핀 방열판](../packages/simcase/thermal_regions2d.md#예제-핀이-있는-방열판)
- [Studio 정상 열전도](../packages/simcase/thermal_studio.md)
- [Studio 과도 열전도](../packages/simcase/thermal_transient_studio.md)


## Python 계약과 수식

- [정상 2차원 열전도](../packages/galerkin/thermal_steady2d.md)
- [사면체 메시의 정상 열전도](../packages/galerkin/thermal3d.md)
- [사면체 메시의 과도 열전도와 열수지](../packages/galerkin/transient_heat3d.md)
- [열 문제의 상태 공간 모델](../packages/galerkin/state_space3d.md)
- [정상 2D 외향 열유속과 대류](../packages/galerkin/thermal_flux_robin.md)
- [주변으로의 표면 복사, 정상·과도 2D·3D(Python)](../packages/galerkin/thermal_radiation.md)
- [자연 대류 h(T) = h0 |T − T_amb|^n, 정상 2D(평면·축대칭)와 3D(Python)](../packages/galerkin/thermal_radiation.md#자연-대류-ht-정상-2d)
- [2D 함체 면 사이 복사 교환, 정상 평면(Python)](../packages/galerkin/enclosure_radiation.md)
- [3D 함체 면 사이 복사 교환, 정상(Python)](../packages/galerkin/enclosure_radiation_3d.md)
- [온도 의존 열전도도 k(T), 정상 2D·3D(Python)](../packages/galerkin/thermal_nonlinear_conductivity.md)
- [고정 P1 메시의 과도 열전도](../packages/galerkin/transient_heat.md)
- [엔탈피법 고체–액체 상변화, 과도 1D·2D(Python)](../packages/galerkin/phase_change.md)
- [엔탈피법 고체–액체 상변화, 사면체 과도 3D(Python)](../packages/galerkin/phase_change3d.md)
- [이름 있는 영역별 구간 상수 재료](../packages/galerkin/multimaterial.md)
- [유동을 함께 푸는 자연 대류: 2D 정상 Boussinesq(Python)](../packages/galerkin/buoyant_flow.md)
- [유동을 함께 푸는 시간에 따른 자연 대류: 2D 과도 Boussinesq(Python)](../packages/galerkin/transient_buoyant_flow.md)
- [유동을 함께 푸는 자연 대류: 3D 정상 Boussinesq(Python)](../packages/galerkin/buoyant_flow3d.md)


## 검증 기록

- [정상 열전도 독립 수용 검증](../packages/galerkin/thermal_independent_validation.md)
- [Outward flux·Robin 열전도의 독립 수용 검증](../packages/galerkin/thermal_flux_robin_independent_validation.md)
- [과도 열전도 검증 계약](../packages/galerkin/transient_heat_validation.md)
- [비정상 열전도 독립 수용 검증](../packages/galerkin/transient_heat_independent_validation.md)
- [Headless 열전도 문서의 독립 검증](../packages/simcase/thermal_simcase_independent_validation.md)
- [정상 열전도 경계 headless 독립 수용](../packages/simcase/steady_boundary_independent_validation.md)
- [정상열 Studio 독립 검증](../packages/simcase/studio_thermal_independent_validation.md)
- [과도 Studio 독립 수용](../packages/simcase/studio_transient_thermal_independent_validation.md)


[모델 구성](../modeling/index.md) · [결과와 신뢰성](../results/index.md) · [전체 물리 문제](index.md)

[열→역학 연계](mechanics.md)

## 내 모델로 확장하기

- [두 재료 벽 만들기: 모델부터 열 흐름 확인까지](../packages/simcase/layered_wall_tutorial.md)
- [단위·부호·경계조건 선택하기](../modeling/boundaries-units.md)
