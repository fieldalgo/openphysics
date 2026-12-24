# 사용 안내

[English](../../../../guide/index.md) | **한국어**

[문서 홈](../index.md)

수행하려는 해석에 따라 읽으세요. 각 링크는 지원 입력과 저장 결과를 설명하는 원문입니다.
Python에서 제공하는 기능이 JSON/CLI나 Studio에도 자동으로 제공되는 것은 아닙니다.

## 첫 Python 해석 튜토리얼

- [첫 열전도 해석: 온도가 다른 두 면 사이의 슬래브](../packages/galerkin/thermal_tutorial.md)
- [첫 Joule 발열 해석: 전력을 열로 전달하기](../packages/galerkin/joule_tutorial.md)
- [첫 열탄성 해석: 열전도에서 역학으로](../packages/galerkin/thermoelastic_tutorial.md)

- [과도 열전도 튜토리얼: 입력 에너지는 어디에 저장될까?](../packages/galerkin/transient_tutorial.md)
- [온도 의존 Joule 튜토리얼: 되먹임과 수렴](../packages/galerkin/temperature_joule_tutorial.md)

## 실행 인터페이스 선택

[모델 구성](../modeling/index.md)과 [물리 문제](../physics/index.md)를 먼저 정한 뒤 선택하세요.

| 경로 | 쓰는 경우 |
|---|---|
| Python | 저수준 엔진, 역학, 명시적 연계와 모델별 수치 제어 |
| JSON/CLI | simcase가 정의한 모델의 검증·실행·저장 |
| Studio | 지원되는 광학 모델과, 직사각형이거나 Studio 영역 한도 안의 재료 영역이 있는 열 모델의 브라우저 편집과 시각화 |

실행 후에는 [결과·내보내기·신뢰성](../results/index.md)을 확인하세요.

## 모델 문서와 결과

- [simcase — 모델 문서와 헤드리스 실행기](../packages/simcase/overview.md)
- [튜토리얼: 내 도파관 해석하기](../packages/simcase/waveguide_tutorial.md)

## 도파관과 공동

- [흡수 도파관 모드](../packages/simcase/lossy_modes.md)
- [PML·누설·일정 반경 모드](../packages/simcase/pml_modes.md)
- [벡터 파장 sweep의 선택형 부분공간 추적](../packages/simcase/vector_subspace_tracking.md)
- [직육면체 공진기 문서와 결과](../packages/simcase/cavity3d.md)

## 열전도와 재료 영역

- [직사각형의 headless 정상 열전도](../packages/simcase/thermal_steady2d.md)
- [정상 외향 열유속·대류 문서](../packages/simcase/thermal_steady_boundary2d.md)
- [직사각형의 headless 과도 열전도](../packages/simcase/thermal_transient2d.md)
- [재료 영역이 있는 열전도 문서](../packages/simcase/thermal_regions2d.md)

## 전기전도와 Joule 발열

- [전기전도·Joule heating 문서](../packages/simcase/electric_joule.md)

## 고체역학·열응력 문서

- [선형탄성·열탄성 문서](../packages/simcase/mechanics2d.md)

## Studio

- [Studio 정상 열전도](../packages/simcase/thermal_studio.md)
- [Studio 과도 열전도](../packages/simcase/thermal_transient_studio.md)
- [튜토리얼: Studio에서 처음 만드는 3D 열 모델](../packages/simcase/studio_3d_tutorial.md)
- [안내: STEP 파일에서 검증한 열·응력 결과까지](../packages/simcase/cad_imported_part_guide.md)
- [안내: 조립체 STEP 파일 열기](../packages/simcase/cad_assembly_step_guide.md)
- [튜토리얼: STEP 파일에서 브래킷의 응력까지](../packages/galerkin/step_stress_tutorial.md)
- [튜토리얼: 셀 하나의 유효 물성과 층판 이론 비교](../packages/galerkin/unit_cell_tutorial.md)

## Python 역학·연계 해석

- [2차원 소변형률 탄성](../packages/galerkin/elasticity2d.md)
- [2D 탄성의 직교좌표계 경계 traction](../packages/galerkin/elasticity_traction.md)
- [처방 온도장 열탄성: 2D 기계 단계](../packages/galerkin/prescribed_temperature_thermoelasticity.md)
- [처방 온도 열탄성과 전체 기계 traction](../packages/galerkin/thermoelastic_traction.md)
- [명시적인 정상 열전도 → 열탄성 기계단계](../packages/galerkin/thermal_mechanical_workflow.md)
- [과도 열전도에서 준정적 역학으로](../packages/galerkin/transient_thermal_mechanical.md)
- [정상 Joule heating](../packages/galerkin/joule_heating.md)
- [온도 의존 정상 Joule heating](../packages/galerkin/temperature_joule_heating.md)

## 실험적 모델 workspace

[작업 공간 빠른 시작](../packages/simcase/workspace_quickstart.md)에서 설치, 설계 두 개, 비교, 복구를 따라 해 보세요. [Workspace 안내](../packages/simcase/workspace.md)는 제한된 광학 실행, 정상 열전도 판과
입력·session 저장을 설명합니다. Heated silicon waveguide는 열 → 광 모드를 결합한 모델 하나로 풉니다.
기존 광학·열 Studio와 파일 형식 및 지원 범위가 다릅니다.

## 내 모델로 확장하기

- [두 재료 벽 만들기: 모델부터 열 흐름 확인까지](../packages/simcase/layered_wall_tutorial.md)
- [단위·부호·경계조건 선택하기](../modeling/boundaries-units.md)
- [저장한 장 읽기와 ParaView 내보내기](../results/saved-results.md)
- [내 계산의 수렴 확인하기](../validation/convergence.md)
- [모델·솔버·결과 오류 진단하기](troubleshooting.md)
- [실행에 경고가 나왔을 때: 코드마다 뜻과 할 일](warnings.md)

- [Python·JSON/CLI·Studio 실행 경로 선택](execution-paths.md)

- [슬래브 해석해로 도파로 검증하기](../validation/slab-tutorial.md)
- [열팽창·응력·반력 해석하기](../results/thermoelastic-controls.md)
- [재현 가능한 계산 기록 보관하기](../results/run-records.md)
