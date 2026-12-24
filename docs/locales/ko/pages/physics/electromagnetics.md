# 전자기

[English](../../../../physics/electromagnetics.md) | **한국어**

[문서 홈](../index.md)

도파관 단면에서 시작해 scalar/vector 모드, 파장 sweep 또는 직육면체 공동을 선택합니다. 2D 산란은 Python 엔진만 사용합니다. 정전기·정자기·축대칭·3D 구동 문서는 [기능 표](../capabilities.md)에 있습니다. PML·누설 모드는 메시와 PML을 독립적으로 검사해야 하는 후보이며, 물리적 pole로 인증된 결과가 아닙니다.

## 실행 경로와 한계

도파관 문서·sweep은 JSON/CLI와 Studio 경로가 있고, 3D 공동은 JSON/CLI만 제공합니다. 각 광학 study의 한계는 모드 계약을 확인하세요.

## 모델 문서와 사용 흐름

- [튜토리얼: 내 도파관 해석하기](../packages/simcase/waveguide_tutorial.md)
- [다중물리 문서: 정상 상태 온도를 광 모드로, n(T)](../packages/simcase/multiphysics_document.md)
- [흡수 도파관 모드](../packages/simcase/lossy_modes.md)
- [PML·누설·일정 반경 모드](../packages/simcase/pml_modes.md)
- [벡터 파장 sweep의 선택형 부분공간 추적](../packages/simcase/vector_subspace_tracking.md)
- [직육면체 공진기 문서와 결과](../packages/simcase/cavity3d.md)


## PCB 전송선(신호·전원 무결성)

[다각형/마스크 단면](../packages/sipi/polygon_sections.md)은 실제 재료 경계를 준정적·분산·표면/체적 도체 해석에 공유합니다.

[인과적 거칠기](../packages/sipi/roughness.md)는 표면 모델의 저항·리액턴스 구성 법칙을 함께 보정합니다.

- [sipi — 준정적 PCB 단면: C, L, G, 임피던스와 결합선 모드](../packages/sipi/overview.md). Python API와 [균일 전송선 네트워크](../packages/sipi/network.md)가 있으며 명시한 RLGC로 S·Touchstone 출력을 계산합니다. [주파수 선로 입력 모델](../packages/sipi/line_model.md)은 메시 하나로 유전체 분산·고주파 도체 표면 손실·RLGC/S를 연결합니다. [유한 금속 전류 확산](../packages/sipi/conductor_diffusion.md)은 명시적 자기 경계에서 R/L을 추출합니다. 3D 구조는 미지원입니다.

## Python 계약과 수식

- [상관 공차 분석과 고정 피치 샘플링](../packages/sipi/study.md)

- [진공 직육면체 PEC 공동 솔버](../packages/galerkin/cavity_solver.md)
- [재료 충전 직육면체 공동 솔버](../packages/galerkin/material_cavity.md)
- [3D 솔버가 공유하는 사면체 메시 형식](../packages/galerkin/mesh3d_format.md)
- [벡터 고유공간 신뢰성](../packages/galerkin/eigenspace_reliability.md)
- [모드 복소 좌표](../packages/galerkin/modal_coordinates.md)
- [도파관 정식화: 모드, 미분, 연성, SI/PI 경로](../packages/galerkin/waveguide_formulation.md)
- [모드 전력·중첩·결합](../packages/galerkin/mode_overlap.md)
- [응력-광학 도파 모드](../packages/galerkin/stress_optic_modes.md)
- [galerkin — OpenPhysics 유한요소 해석 엔진](../packages/galerkin/overview.md)


## 검증 기록

- [galerkin 단계별 검증 결과(2026-09-05)](../packages/galerkin/milestone_validation.md)
- [진공 PEC 직육면체 공진기 독립 검증 계획](../packages/galerkin/cavity3d_validation.md)
- [교대 Kuhn 공진기 mesh의 독립 검증](../packages/galerkin/cavity3d_alternating_validation.md)
- [직육면체 PEC 111 doublet: 부호 있는 평균 수렴 진단](../packages/galerkin/cavity3d_convergence_diagnosis.md)


[모델 구성](../modeling/index.md) · [결과와 신뢰성](../results/index.md) · [전체 물리 문제](index.md)

SIPI는 [단면 템플릿·버전 JSON·목표 임피던스 설계](../packages/sipi/design.md)도 제공합니다.

[SIPI DC·AC 도체 내부 전류 확산](../packages/sipi/conductor_diffusion.md)은 유한 금속 부피와 자기 경계를 명시합니다. 유전체 기하 일치는 별도 계약입니다.

[동일 기하 유한 금속·유전체 DC/AC RLGC와 버전 JSON](../packages/sipi/volume_line.md).

[Touchstone 입력과 명시적 네트워크 비교](../packages/sipi/touchstone.md).

[종단 네트워크 V/I와 주파수 누화](../packages/sipi/termination.md)는 명시 Thevenin 소스·수동 임피던스를 쓰는 Python 전용 API입니다.

- [회로 입력 저장: 형상/네트워크·소스·부하·누화](../packages/sipi/circuit_document.md)

- [고리 전류의 축대칭 인덕턴스(H_phi): 비아 barrel, 판, 동축 귀환](../packages/galerkin/axisymmetric_inductance.md)

- [주파수 영역 축대칭 TM0: 동축·반경 포트, 열린 공간, S 파라미터](../packages/galerkin/axisymmetric_tm0.md)

- [패널 정전기: 경계 패널 계산기의 공개 SI API](../packages/galerkin/panel_electrostatics.md)

- [첫 정전기 해석: 회로 기판 위의 두 배선](../packages/galerkin/electrostatics_tutorial.md)
- [첫 절연 계산: 기름과 프레스보드에 건 직류 전압](../packages/simcase/em_electroquasistatic_tutorial.md)
- [첫 버스바 계산: 두 구리 막대의 교류](../packages/simcase/em_eddy_current_tutorial.md)

- [2D 정전기: 선형 유전체 안의 정해진 전위 도체](../packages/galerkin/electrostatics.md); 문서로: [2D 정전기 문서(`em.electrostatics2d`)](../packages/simcase/em_electrostatics2d.md)
- [준정전 해석: 전하 이완과 손실 유전체, 2D·3D](../packages/galerkin/electroquasistatic.md); 문서로: [2D 준정전 문서(`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`)](../packages/simcase/em_electroquasistatic2d.md), [3D(`em.transient_electroquasistatic3d`, `em.electroquasistatic3d`)](../packages/simcase/em_electroquasistatic3d.md)
- [2D 반도체 drift–diffusion: 정상 pn 접합, 다이오드, MOS 커패시터](../packages/galerkin/semiconductor.md)

- [2D 정자기: 평면 A_z와 축대칭 A_phi, 인덕턴스 행렬](../packages/galerkin/magnetostatics.md); 문서로: [2D 정자기 문서(`em.magnetostatics2d`)](../packages/simcase/em_magnetostatics2d.md)

- [2D 과도 와전류](../packages/galerkin/transient_eddy_current.md); 문서로: [2D 과도 와전류(`em.transient_eddy2d`)](../packages/simcase/em_transient_eddy2d.md)
- [2D 과도 와전류와 회로의 결합](../packages/galerkin/circuit_eddy_current.md)
- [2D 회전기와 회로의 결합: 정류기와 구동](../packages/galerkin/circuit_rotating_machine.md)
- [3D 과도 와전류와 회로의 결합](../packages/galerkin/circuit_eddy_current_3d.md)

- [첫 전동기 해석: 자속선과 토크](../packages/galerkin/rotating_machine_tutorial.md)

- [2D 회전기: 도는 회전자, 토크, 역기전력, 코깅](../packages/galerkin/rotating_machine.md); 문서로: [2D 회전기(`em.rotating_machine2d`, `em.rotating_machine_static2d`)](../packages/simcase/em_rotating_machine2d.md)

- [3D 정전기와 정전 용량 행렬](../packages/galerkin/electrostatics_3d.md); 문서로: [3D 정전기 문서(`em.electrostatics3d`)](../packages/simcase/em_electrostatics3d.md)
- [도체와 유전체가 받는 정전기력](../packages/galerkin/electrostatic_force.md)
- [첫 정전 구동 해석: 전압에 끌려 내려앉는 보](../packages/galerkin/electrostatic_actuation_tutorial.md)

- [2D 정전 구동과 풀인](../packages/galerkin/electrostatic_actuation.md); 문서로: [`em.electrostatic_actuation2d`](../packages/simcase/em_electrostatic_actuation2d.md)
- [초기응력이 있는 3D 정전 구동, 풀인, 고유진동수](../packages/galerkin/electrostatic_actuation3d.md)

- [3D 정자기](../packages/galerkin/magnetostatics_3d.md), [3D 와전류](../packages/galerkin/eddy_current_3d.md), [3D 과도 와전류](../packages/galerkin/transient_eddy_current_3d.md); 문서로: [3D 정자기·와전류 문서(`em.magnetostatics3d`, `em.eddy_current3d`)](../packages/simcase/em_magnetic3d.md), [3D 과도 와전류(`em.transient_eddy3d`)](../packages/simcase/em_transient_eddy3d.md), [3D 정상 상태 움직이는 도체(`em.moving_conductor3d`)](../packages/simcase/em_moving_conductor3d.md)
- [주어진 전기장·자기장 속 전하 입자](../packages/galerkin/particle_tracing.md); 문서로: [3D 입자·광선 추적 문서(`em.charged_particles3d`)](../packages/simcase/tracing3d.md)
- [첫 광선 추적: 빛을 모으는 평평한 막대](../packages/galerkin/ray_tracing_tutorial.md)
- [렌즈와 분포 매질 속 기하광학 광선](../packages/galerkin/ray_tracing.md);
문서로: [3D 입자·광선 추적 문서(`em.rays3d`)](../packages/simcase/tracing3d.md)

- [2D 와전류: 긴 도체의 직렬 임피던스 행렬, 표피·근접 효과](../packages/galerkin/eddy_current.md); 문서로: [주파수에서의 2D 와전류(`em.eddy_current2d`)](../packages/simcase/em_eddy_current2d.md)

- [축대칭 와전류: 도체 판·원통 위 코일 임피던스](../packages/galerkin/eddy_current_axisymmetric.md)

- [이미 구한 자기장의 철손: Steinmetz, iGSE, Bertotti 분리](../packages/galerkin/core_loss.md)

- [균질 Laplace 경계 패널: 계약과 검증](../packages/galerkin/laplace_boundary.md)

- [양면 접지 균질 Laplace 패널](../packages/galerkin/two-ground.md)

- [접지 벽 없는 균질 Laplace 패널(unbacked 선로)](../packages/galerkin/open-box.md)
