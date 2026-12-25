# API·문서 계약

[English](../../../../reference/index.md) | **한국어**

[문서 홈](../index.md)

입력·출력·단위·한계의 기준 문서는 아래 패키지별 페이지입니다. 이 목차는 수기로 작성된
계약을 연결하며, 자동 생성된 전체 API 목록은 아닙니다. 독립 수용 결과는 [검증](../validation/index.md)을 보세요.

## 패키지 개요

- [galerkin — OpenPhysics 유한요소 해석 엔진](../packages/galerkin/overview.md)
- [galerkin-refsol — galerkin 검증용 참조해](../packages/galerkin-refsol/overview.md)
- [gmshio — Gmsh와 링크하지 않고 galerkin에 메시 제공](../packages/gmshio/overview.md)
- [meshine — 여러 재료로 구성된 평면 영역의 소형 품질 삼각형 메시 생성기](../packages/meshine/overview.md)
- [meshloom — 정확 산술 컴파일 커널을 가진 사면체 메시 생성](../packages/meshloom/overview.md)
- [openphysics](../packages/openphysics/overview.md)
- [physmat — 물리 솔버용 재료 물성](../packages/physmat/overview.md)
- [simcase — 모델 문서와 헤드리스 실행기](../packages/simcase/overview.md)
- [sipi — PCB 단면의 신호·전원 무결성](../packages/sipi/overview.md)

## galerkin 계약

- [진공 직육면체 PEC 공동 솔버](../packages/galerkin/cavity_solver.md)
- [벡터 고유공간 신뢰성](../packages/galerkin/eigenspace_reliability.md)
- [2차원 소변형률 탄성](../packages/galerkin/elasticity2d.md)
- [2D 탄성의 직교좌표계 경계 traction](../packages/galerkin/elasticity_traction.md)
- [2D 정상 전기전도](../packages/galerkin/electric_steady2d.md)
- [정상 Joule heating](../packages/galerkin/joule_heating.md)
- [재료 충전 직육면체 공동 솔버](../packages/galerkin/material_cavity.md)
- [정형 메시의 칸 대각선](../packages/galerkin/mesh_diagonals.md)
- [3D 솔버가 공유하는 사면체 메시 형식](../packages/galerkin/mesh3d_format.md)
- [모드 복소 좌표](../packages/galerkin/modal_coordinates.md)
- [모드 전력·중첩·결합](../packages/galerkin/mode_overlap.md)
- [이름 있는 영역별 구간 상수 재료](../packages/galerkin/multimaterial.md)
- [처방 온도장 열탄성: 2D 기계 단계](../packages/galerkin/prescribed_temperature_thermoelasticity.md)
- [온도 의존 정상 Joule heating](../packages/galerkin/temperature_joule_heating.md)
- [정상 2D 외향 열유속과 대류](../packages/galerkin/thermal_flux_robin.md)
- [명시적인 정상 열전도 → 열탄성 기계단계](../packages/galerkin/thermal_mechanical_workflow.md)
- [정상 2차원 열전도](../packages/galerkin/thermal_steady2d.md)
- [사면체 메시의 정상 열전도](../packages/galerkin/thermal3d.md)
- [처방 온도 열탄성과 전체 기계 traction](../packages/galerkin/thermoelastic_traction.md)
- [고정 P1 메시의 과도 열전도](../packages/galerkin/transient_heat.md)
- [과도 열전도에서 준정적 역학으로](../packages/galerkin/transient_thermal_mechanical.md)

## physmat 계약

- [physmat.units — 물리량 등록부와 정확한 단위 변환기](../packages/physmat/units.md)

## simcase 계약

- [문서 형식 0.3: 정확한 읽기, 슬롯 표, 진단](../packages/simcase/document_format.md)
- [물리 공급자: 공급자 프로토콜과 manifest(0.x 동안 불안정)](../packages/simcase/providers.md)
- [다중물리 문서: 한 형상 위의 여러 물리, 결합과 그 결과](../packages/simcase/multiphysics_document.md)
- [매개변수 스윕의 한 점: `sweep_point`와 `sweep_values`](../packages/simcase/sweep_point.md)
- [형상 문서: 0단계 계약](../packages/simcase/geometry_document.md)
- [버전 1 형상 읽기(1단계)](../packages/simcase/geometry_reader.md)
- [정확 2D 형상 엔진(2단계)](../packages/simcase/geometry_engine.md)
- [meshloom을 거치는 3D 상자와 판 층(5단계, 실험 단계)](../packages/simcase/geometry_engine3d.md)
- [layers 구성 요소를 Wavebit RCWA 스택으로(3단계 첫 변환, 실험 단계)](../packages/simcase/geometry_wavebit.md)
- [Studio 형상 실험실(실험적)](../packages/simcase/geometry_lab.md)
- [Studio 3D 보기(실험적)](../packages/simcase/studio_3d.md)
- [직육면체 공진기 문서와 결과](../packages/simcase/cavity3d.md)
- [전기전도·Joule heating 문서](../packages/simcase/electric_joule.md)
- [흡수 도파관 모드](../packages/simcase/lossy_modes.md)
- [PML·누설·일정 반경 모드](../packages/simcase/pml_modes.md)
- [재료 영역이 있는 열전도 문서](../packages/simcase/thermal_regions2d.md)
- [3D 구성 요소의 정상 열(`thermal.steady3d`)](../packages/simcase/thermal_steady3d.md)
- [열 문서의 온도 의존 열전도도(`temperature_table`)](../packages/simcase/thermal_conductivity_table.md)
- [열 문서의 면 사이 복사 교환(`enclosure_radiation`)](../packages/simcase/thermal_enclosure_radiation.md)
- [3D 구성 요소의 정상 Joule 가열(`joule.steady3d`)](../packages/simcase/joule_steady3d.md)
- [3D 구성 요소의 과도 열(`thermal.transient3d`)](../packages/simcase/thermal_transient3d.md)
- [층류 유동 속 공액 열전달(`thermal.conjugate2d`, `thermal.conjugate3d`)](../packages/simcase/conjugate_heat.md)
- [2D 문서의 자연 대류(`thermal.buoyant2d`)](../packages/simcase/buoyant_flow.md)
- [2D 문서의 시간에 따른 자연 대류(`thermal.transient_buoyant2d`)](../packages/simcase/transient_buoyant_flow.md)
- [문서로 만드는 상태 공간 모델(`thermal.state_space3d`, `mechanics.state_space3d`)](../packages/simcase/state_space3d.md)
- [3D 구성 요소의 과도 Joule 가열(`joule.transient3d`)](../packages/simcase/joule_transient3d.md)
- [3D 구성 요소의 열전 냉각기와 발전 소자(`thermoelectric.steady3d`, `thermoelectric.transient3d`)](../packages/simcase/thermoelectric3d.md)
- [3D 구성 요소의 유도 가열(`em.induction_heating3d`)](../packages/simcase/em_induction_heating3d.md)
- [회전체의 유도 가열(`em.induction_heating_axisymmetric`)](../packages/simcase/em_induction_heating_axisymmetric.md)
- [선형탄성·열탄성 문서](../packages/simcase/mechanics2d.md)
- [정상 2D 유동 문서(`flow.stokes2d`, `flow.navier_stokes2d`)](../packages/simcase/flow2d.md)
- [정상 3D 유동 문서(`flow.stokes3d`, `flow.navier_stokes3d`)](../packages/simcase/flow3d.md)
- [과도 유동 문서(`flow.transient_navier_stokes2d`, `flow.transient_navier_stokes3d`)](../packages/simcase/transient_flow.md)
- [유체-구조 문서(`fsi.steady2d`, `fsi.transient2d`)](../packages/simcase/fsi2d.md)
- [압축성 유동 문서(`flow.compressible2d`)](../packages/simcase/compressible_flow2d.md)
- [액체금속 문서(`flow.mhd_duct2d`, `flow.mhd2d`)](../packages/simcase/mhd2d.md)
- [3D 액체금속 관로 문서(`flow.mhd3d`)](../packages/simcase/mhd3d.md)
- [윤활 접촉 문서(`mechanics.elastohydrodynamic_contact`)](../packages/simcase/elastohydrodynamic_contact.md)
- [2D 정전기 문서(`em.electrostatics2d`)](../packages/simcase/em_electrostatics2d.md)
- [2D 정자기 문서(`em.magnetostatics2d`)](../packages/simcase/em_magnetostatics2d.md)
- [2D 과도 와전류(`em.transient_eddy2d`)](../packages/simcase/em_transient_eddy2d.md)
- [주파수에서의 2D 와전류(`em.eddy_current2d`)](../packages/simcase/em_eddy_current2d.md)
- [2D 회전기(`em.rotating_machine2d`, `em.rotating_machine_static2d`)](../packages/simcase/em_rotating_machine2d.md)
- [3D 정전기 문서(`em.electrostatics3d`)](../packages/simcase/em_electrostatics3d.md)
- [정전 구동 문서(`em.electrostatic_actuation2d`)](../packages/simcase/em_electrostatic_actuation2d.md)
- [2D 준정전 문서(`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`)](../packages/simcase/em_electroquasistatic2d.md)
- [3D 준정전 문서(`em.transient_electroquasistatic3d`, `em.electroquasistatic3d`)](../packages/simcase/em_electroquasistatic3d.md)
- [3D 입자·광선 추적 문서(`em.charged_particles3d`, `flow.particles3d`, `em.rays3d`)](../packages/simcase/tracing3d.md)
- [3D 정자기·와전류 문서(`em.magnetostatics3d`, `em.eddy_current3d`)](../packages/simcase/em_magnetic3d.md)
- [3D 과도 와전류(`em.transient_eddy3d`)](../packages/simcase/em_transient_eddy3d.md)
- [3D 정상 상태 움직이는 도체(`em.moving_conductor3d`)](../packages/simcase/em_moving_conductor3d.md)
- [지지된 3D 구성 요소의 고유진동수(`mechanics.modes3d`)](../packages/simcase/mechanics_modes3d.md)
- [설계 스펙트럼에 대한 3D 구성 요소의 최대 응답(`mechanics.response_spectrum3d`)](../packages/simcase/mechanics_response_spectrum3d.md)
- [랜덤 기저 진동에 대한 3D 구성 요소의 RMS 응답(`mechanics.random_vibration3d`)](../packages/simcase/mechanics_random_vibration3d.md)
- [정적 하중을 받는 3D 구성 요소의 고유진동수(`mechanics.prestressed_modes3d`)](../packages/simcase/mechanics_prestressed_modes3d.md)
- [정적 하중을 받는 3D 구성 요소의 조화 응답(`mechanics.prestressed_harmonic3d`)](../packages/simcase/mechanics_prestressed_harmonic3d.md)
- [도는 3D 구성 요소의 진동(`mechanics.rotating_modes3d`)](../packages/simcase/mechanics_rotating_modes3d.md)
- [한 조각으로 푸는 바퀴의 고유진동수(`mechanics.cyclic_modes3d`)](../packages/simcase/mechanics_cyclic3d.md)
- [한 조각으로 푸는 바퀴의 정적 응력(`mechanics.cyclic_elasticity3d`)](../packages/simcase/mechanics_cyclic3d.md#static-loads)
- [지지된 3D 구성 요소의 선형 좌굴(`mechanics.buckling3d`)](../packages/simcase/mechanics_buckling3d.md)
- [3D 구성 요소의 위상 최적화(`mechanics.topology3d`)](../packages/simcase/mechanics_topology3d.md)
- [2D 구성 요소의 위상 최적화(`mechanics.topology2d`)](../packages/simcase/mechanics_topology2d.md)
- [2D 계면의 박리(`mechanics.cohesive2d`)](../packages/simcase/mechanics_cohesive2d.md)
- [3D 계면의 박리(`mechanics.cohesive3d`)](../packages/simcase/mechanics_cohesive3d.md)
- [상자 안 균열의 응력 확대 계수(`mechanics.crack3d`)](../packages/simcase/mechanics_crack3d.md)
- [상자 안 균열의 피로 수명(`results.crack_growth`)](../packages/simcase/crack_life.md)
- [주기 단위 셀의 유효 물성(`mechanics.homogenization2d`, `mechanics.homogenization3d`, `thermal.homogenization2d`, `thermal.homogenization3d`)](../packages/simcase/homogenization.md)
- [판과 쉘(`mechanics.plate2d`, `mechanics.shell3d`)](../packages/simcase/mechanics_shell.md)
- [큰 처짐의 쉘, 좌굴을 지나서(`mechanics.shell_large_displacement3d`)](../packages/simcase/shell_large_displacement3d.md)
- [판과 쉘의 적층과 파손](../packages/simcase/mechanics_laminate.md)
- [2D 구성 요소의 상장 취성 파괴(`mechanics.phase_field_fracture2d`)](../packages/simcase/mechanics_phase_field_fracture2d.md)
- [실험 단계: 부서질 때까지 당긴 적층판(`mechanics.laminate_damage2d`)](../packages/simcase/mechanics_laminate_damage2d.md)
- [3D 구성 요소의 상장 취성 파괴(`mechanics.phase_field_fracture3d`)](../packages/simcase/mechanics_phase_field_fracture3d.md)
- [얇은 막: 베어링, 기체 막, 압착 판(`flow.thin_film2d`)](../packages/simcase/thin_film2d.md)
- [2D 다공성 매질: 다르시 유동과 Biot 압밀(`flow.darcy2d`, `flow.darcy_transient2d`, `mechanics.poroelasticity2d`)](../packages/simcase/porous2d.md)
- [토양의 2D 변포화 유동(`flow.richards2d`)](../packages/simcase/richards2d.md)
- [3D 골조(`mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d`)](../packages/simcase/frame3d.md)
- [대변위 3D 골조(`mechanics.frame_large_displacement3d`)](../packages/simcase/frame_large_displacement3d.md)
- [지지된 3D 구성 요소의 조화 응답(`mechanics.harmonic3d`)](../packages/simcase/mechanics_harmonic3d.md)
- [3D 구성 요소의 음향–구조 연성 응답(`mechanics.vibroacoustic3d`)](../packages/simcase/mechanics_vibroacoustic3d.md)
- [3D 유체의 음압과 음향 모드(`acoustics.pressure3d`, `acoustics.modes3d`)](../packages/simcase/acoustics3d.md)
- [벽의 점성·열 손실이 있는 소리(`acoustics.thermoviscous2d`)](../packages/simcase/acoustics_thermoviscous2d.md)
- [지지된 3D 구성 요소의 과도 응답(`mechanics.transient3d`)](../packages/simcase/mechanics_transient3d.md)
- [문서의 응력 이력에서 구하는 피로 수명(`results.fatigue`)](../packages/simcase/fatigue_life.md)
- [지지된 3D 구성 요소의 정적 압전(`piezoelectric.static3d`)](../packages/simcase/piezoelectric_static3d.md)
- [압전 3D 구성 요소의 공진·반공진(`piezoelectric.modes3d`)](../packages/simcase/piezoelectric_modes3d.md)
- [압전 3D 구성 요소의 조화 응답과 어드미턴스(`piezoelectric.harmonic3d`)](../packages/simcase/piezoelectric_harmonic3d.md)
- [3D 구성 요소의 하중 아래 정적 응력(`mechanics.elasticity3d`)](../packages/simcase/mechanics_elasticity3d.md)
- [3D 구성 요소의 볼트, 이음, 링크, 스프링](../packages/simcase/mechanics_connections3d.md)
- [하중 경로를 따른 3D 구성 요소의 J2 소성(`mechanics.plasticity3d`)](../packages/simcase/mechanics_plasticity3d.md)
- [3D 구성 요소의 대변형 J2 소성(`mechanics.finite_strain_plasticity3d`)](../packages/simcase/mechanics_finite_plasticity3d.md)
- [초탄성 3D 구성 요소의 대변형(`mechanics.hyperelasticity3d`)](../packages/simcase/mechanics_hyperelasticity3d.md)
- [3D 몸체의 접촉, 마찰 없음 또는 Coulomb 마찰(`mechanics.contact3d`)](../packages/simcase/mechanics_contact3d.md)
- [평면 몸체의 접촉, 작은 미끄러짐 또는 대미끄러짐(`mechanics.contact2d`)](../packages/simcase/mechanics_contact2d.md)
- [3D 구성 요소의 정상 열 후 열응력(`mechanics.thermoelastic3d`)](../packages/simcase/mechanics_thermoelastic3d.md)
- [직사각형의 headless 정상 열전도](../packages/simcase/thermal_steady2d.md)
- [정상 외향 열유속·대류 문서](../packages/simcase/thermal_steady_boundary2d.md)
- [Studio 정상 열전도](../packages/simcase/thermal_studio.md)
- [직사각형의 headless 과도 열전도](../packages/simcase/thermal_transient2d.md)
- [Studio 과도 열전도](../packages/simcase/thermal_transient_studio.md)
- [벡터 파장 sweep의 선택형 부분공간 추적](../packages/simcase/vector_subspace_tracking.md)

- [실험적 workspace와 파일 계약](../packages/simcase/workspace.md)
- [CAD 문서 버전 4 계약](../packages/simcase/cad_document_v4.md)
- [CAD 문서 버전 5 계약](../packages/simcase/cad_document_v5.md)
- [CAD 문서 버전 6 계약](../packages/simcase/cad_document_v6.md)
- [CAD 문서 버전 7 계약](../packages/simcase/cad_document_v7.md)
- [CAD 문서 버전 8 계약](../packages/simcase/cad_document_v8.md)
- [CAD 문서 버전 9 계약](../packages/simcase/cad_document_v9.md)
- [CAD 문서 버전 10 계약(계획)](../packages/simcase/cad_document_v10.md)
- [CAD 문서 버전 11 계약(계획)](../packages/simcase/cad_document_v11.md)
- [CAD 문서 버전 12 계약(계획)](../packages/simcase/cad_document_v12.md)
- [CAD 문서 버전 13 계약(계획)](../packages/simcase/cad_document_v13.md)
- [CAD 문서 버전 14 계약(계획)](../packages/simcase/cad_document_v14.md)
- [CAD 7c단계 계약: 부품을 바꾼 뒤의 접촉, 지원하는 규모와 정확도(계획)](../packages/simcase/cad_stage7c.md)
- [Studio CAD 지원 범위와 한도](../packages/simcase/cad_support.md)

## SIPI 계약

- [다각형 도체·국소 유전체·마스크·추가 스트립라인과 JSONv3](../packages/sipi/polygon_sections.md)

- [인과적 Huray 표면 법칙과 선로 JSON v2](../packages/sipi/roughness.md)

- [단면 템플릿·JSON·목표 임피던스 설계](../packages/sipi/design.md)

- [균일 전송선 RLGC·S·Touchstone](../packages/sipi/network.md)
- [사다리꼴 도체·평탄 코팅 계약과 검증](../packages/sipi/manufacturing_sections.md)
- [주파수 의존 유전체 모델·추출](../packages/sipi/dielectrics.md)
- [고주파 도체 표면 손실](../packages/sipi/conductor.md)
- [공유 메시의 주파수 선로 입력 모델](../packages/sipi/line_model.md)

- [상관 공차 분석과 고정 피치 샘플링](../packages/sipi/study.md)


- [DC·AC 도체 부피 메시, 전류 확산과 잔차](../packages/sipi/conductor_diffusion.md)

[동일 기하 유한 금속·유전체 DC/AC RLGC와 버전 JSON](../packages/sipi/volume_line.md).

[Touchstone 입력과 명시적 네트워크 비교](../packages/sipi/touchstone.md).

- [종단 네트워크와 주파수 누화](../packages/sipi/termination.md)

- [회로 입력 저장: 형상/네트워크·소스·부하·누화](../packages/sipi/circuit_document.md)

- [고리 전류의 축대칭 인덕턴스(H_phi): 비아 barrel, 판, 동축 귀환](../packages/galerkin/axisymmetric_inductance.md)

- [주파수 영역 축대칭 TM0: 동축·반경 포트, 열린 공간, S 파라미터](../packages/galerkin/axisymmetric_tm0.md)

- [패널 정전기: 경계 패널 계산기의 공개 SI API](../packages/galerkin/panel_electrostatics.md)

- [균질 Laplace 경계 패널: 계약과 검증](../packages/galerkin/laplace_boundary.md)

- [양면 접지 균질 Laplace 패널](../packages/galerkin/two-ground.md)
