# OpenPhysics로 풀 수 있는 문제

[English](../../../capabilities.md) | **한국어**

[문서 홈](index.md)

기능마다 한 행입니다. 한 차원의 물리 하나에 대해, 그것을 푸는 `galerkin`의 Python 엔진 모듈,
그것을 실행하는 `simcase` JSON 문서 유형, Studio가 그 문서를 실행하는지를 적습니다. 마지막 열은
검증이 실린 문서로 연결합니다.

| 열 | 뜻 |
|---|---|
| 차원 | 2D(평면, 단위 깊이당), 축대칭 또는 3D. 구조의 판과 쉘 모델은 "2D 판, 3D 쉘" |
| 시간 | 정상, 과도(시간 적분), 모드(고유값: 모드, 고유진동수, 좌굴), 주파수(시간 조화 응답). "정상(하중 단계)"는 증분으로 푸는 준정적 비선형 해석 |
| 선형성 | 선형, 비선형, 또는 "선형; 비선형 X": 기본은 선형이고 X를 쓸 때만 비선형. 예: k(T), σ(T), 복사, B-H 곡선 |
| Python 엔진 | `galerkin`의 모듈. "(비공개)"는 이름이 밑줄로 시작해 예고 없이 바뀔 수 있는 모듈 |
| JSON 문서 | `python -m simcase run`과 `simcase.run`의 문서 유형. "Python만"은 이를 실행하는 문서가 없다는 뜻 |
| Studio | 행의 문서 유형을 Studio가 모두 실행하면 "예", 일부만이면 "일부", 아니면 "아니요" |

<!-- capability-table:begin -->
| 물리 | 차원 | 시간 | 선형성 | Python 엔진 | JSON 문서 | Studio | 검증 |
|---|---|---|---|---|---|---|---|
| **열** | | | | | | | |
| 정상 열전도 | 2D | 정상 | 선형; 비선형 k(T) | `thermal` | `thermal.steady2d` | 예 | [문서](packages/galerkin/thermal_independent_validation.md) |
| 과도 열전도 | 2D | 과도 | 선형; 비선형 k(T) | `transient_heat` | `thermal.transient2d` | 예 | [문서](packages/galerkin/transient_heat_validation.md) |
| 정상 열전도 | 3D | 정상 | 선형; 비선형 k(T), 복사, 자연 대류 | `thermal3d` | `thermal.steady3d` | 예 | [문서](packages/galerkin/thermal3d.md#검증) |
| 과도 열전도 | 3D | 과도 | 선형; 비선형 k(T), 복사 | `transient_heat3d` | `thermal.transient3d` | 예 | [문서](packages/simcase/thermal_transient3d.md#검증) |
| 참여 매질의 열복사 | 2D | 정상 | 비선형 | `participating_radiation` | `thermal.participating_radiation2d` | 아니요 | [문서](packages/galerkin/participating_radiation.md#검증) |
| 상변화(엔탈피법) | 2D | 과도 | 비선형 | `phase_change` | `thermal.phase_change2d` | 아니요 | [문서](packages/galerkin/phase_change.md#검증) |
| 상변화(엔탈피법) | 3D | 과도 | 비선형 | `phase_change3d` | `thermal.phase_change3d` | 아니요 | [문서](packages/galerkin/phase_change3d.md#검증) |
| 주어진 유동 속 복합 열전달 | 2D | 정상 | 선형 | `conjugate_heat` | `thermal.conjugate2d` | 예 | [문서](packages/simcase/conjugate_heat.md#검증) |
| 주어진 유동 속 복합 열전달 | 3D | 정상 | 선형 | `conjugate_heat3d` | `thermal.conjugate3d` | 예 | [문서](packages/simcase/conjugate_heat.md#검증) |
| 주어진 RANS 유동 속 난류 강제 대류(실험적) | 2D | 정상 | 선형 | `turbulent_heat` | Python만 | 아니요 | [문서](packages/galerkin/turbulent_heat.md#검증) |
| 주어진 유동 속 복합 열전달 | 2D | 과도 | 선형 | `transient_conjugate_heat` | `thermal.transient_conjugate2d` | 아니요 | [문서](packages/simcase/transient_conjugate_heat.md#검증) |
| 정상 열전도 적응 격자 세분 | 2D | 정상 | 선형 | `adaptive` | Python만 | 아니요 | [문서](packages/galerkin/adaptive2d.md#검증) |
| 정상 열전도 적응 격자 세분 | 3D | 정상 | 선형 | `adaptive3d` | Python만 | 아니요 | [문서](packages/galerkin/adaptive3d.md#검증) |
| 입력과 출력에 이름이 있는 상태 공간 모델 | 3D | 과도, 주파수 | 선형 | `state_space3d` | `thermal.state_space3d` | 아니요 | [문서](packages/simcase/state_space3d.md#검증) |
| 영역 전도도 축소기저 스윕 | 2D | 정상 | 선형 | `reduced_basis` | Python만 | 아니요 | [문서](packages/galerkin/reduced_basis.md#검증) |
| 주기 단위 셀: 유효 전도도와 강성 | 2D, 3D | 정상 | 선형 | `homogenization` | `mechanics.homogenization2d`, `mechanics.homogenization3d`, `thermal.homogenization2d`, `thermal.homogenization3d` | 예 | [문서](packages/simcase/homogenization.md#검증) |
| **전기 전도와 줄 가열** | | | | | | | |
| 정상 전기 전도 | 2D | 정상 | 선형 | `electric` | `electric.steady2d` | 아니요 | [문서](packages/galerkin/electric_steady2d.md#검증과-한계) |
| 정상 줄 가열 | 2D | 정상 | 선형; 비선형 σ(T) | `joule_heating`, `temperature_joule_heating` | `joule.steady2d`, `joule.temperature2d` | 예 | [문서](packages/galerkin/temperature_joule_heating.md) |
| 정상 전기 전도 | 3D | 정상 | 선형 | `electric3d` | `electric.steady3d` | 아니요 | [문서](packages/simcase/electric_steady3d.md#검증) |
| 정상 줄 가열 | 3D | 정상 | 선형; 비선형 σ(T) | `steady_joule_heat3d` | `joule.steady3d` | 예 | [문서](packages/galerkin/steady_joule_heat3d.md#검증) |
| 열전 냉각과 발전 | 3D | 정상 | 비선형 | `thermoelectric3d` | `thermoelectric.steady3d` | 예 | [문서](packages/galerkin/thermoelectric3d.md#검증) |
| 열전 냉각과 발전 | 3D | 과도 | 비선형 | `transient_thermoelectric3d` | `thermoelectric.transient3d` | 예 | [문서](packages/galerkin/thermoelectric3d.md#과도) |
| 과도 줄 가열 | 3D | 과도 | 선형; 비선형 σ(T) | `transient_joule_heat3d` | `joule.transient3d` | 아니요 | [문서](packages/simcase/joule_transient3d.md#검증) |
| **전자기** | | | | | | | |
| 도파로 모드와 파장 스윕 | 2D | 모드 | 선형 | `waveguide` | `em.modes2d` | 예 | [문서](packages/galerkin/waveguide_formulation.md#8-검증-포인터와-한계) |
| 응력광학 도파로 모드 | 2D | 모드 | 선형 | `stress_optic` | Python만 | 아니요 | [문서](packages/galerkin/stress_optic_modes.md#검증등록한-기준과-측정값) |
| 정전기와 정전용량 | 2D, 축대칭 | 정상 | 선형 | `electrostatics` | `em.electrostatics2d` | 아니요 | [문서](packages/galerkin/electrostatics.md#검증) |
| 정전기와 정전용량 | 3D | 정상 | 선형 | `electrostatics3d`, `electrostatics3d_open` | `em.electrostatics3d` | 아니요 | [문서](packages/galerkin/electrostatics_3d.md#검증) |
| 도체와 유전체가 받는 정전기력 | 2D, 축대칭, 3D | 정상 | 선형 | `electrostatic_force` | Python만 | 아니요 | [문서](packages/galerkin/electrostatic_force.md#검증) |
| 탄성 전극의 정전 구동, 풀인, 고유진동수 | 2D | 정상, 모드 | 비선형 | `electrostatic_actuation`, `_actuation_vibration` (비공개) | `em.electrostatic_actuation2d` | 예 | [문서](packages/simcase/em_electrostatic_actuation2d.md#검증) |
| 준정전 해석: 전하 이완, 손실 유전체 | 2D, 축대칭 | 과도, 주파수 | 선형 | `electroquasistatic` | `em.transient_electroquasistatic2d`, `em.electroquasistatic2d` | 아니요 | [문서](packages/simcase/em_electroquasistatic2d.md#검증-2026-12-24) |
| 준정전 해석: 전하 이완, 손실 유전체 | 3D | 과도, 주파수 | 선형 | `electroquasistatic3d` | `em.transient_electroquasistatic3d`, `em.electroquasistatic3d` | 아니요 | [문서](packages/simcase/em_electroquasistatic3d.md#검증-2026-12-24) |
| 초기응력이 있는 단단한 3D 구조의 정전 구동, 풀인, 고유진동수 | 3D | 정상 | 비선형 | `electrostatic_actuation3d`, `_actuation3d`, `_actuation_vibration3d` (비공개) | Python만 | 아니요 | [문서](packages/galerkin/electrostatic_actuation3d.md#검증) |
| 경계요소(패널) 정전기 | 3D | 정상 | 선형 | `panel_electrostatics` | Python만 | 아니요 | [문서](packages/galerkin/panel_electrostatics.md#검증) |
| 반도체 drift-diffusion | 2D | 정상 | 비선형 | `semiconductor`, `_drift_diffusion` (비공개) | `semiconductor.steady2d` | 예 | [문서](packages/galerkin/semiconductor.md#검증) |
| 주어진 장 속 전하 입자와 항력 입자 | 3D | 과도 | 비선형 | `particle_tracing` | `em.charged_particles3d`, `flow.particles3d` | 예 | [문서](packages/galerkin/particle_tracing.md#검증) |
| 굴절률이 주어진 영역 속 기하광학 광선 | 3D | — | 비선형 | `ray_tracing` | `em.rays3d` | 예 | [문서](packages/galerkin/ray_tracing.md#검증) |
| 정자기 | 2D, 축대칭 | 정상 | 선형; 비선형 B-H | `magnetostatics` | `em.magnetostatics2d` | 아니요 | [문서](packages/galerkin/magnetostatics.md#검증) |
| 정자기와 와전류 | 3D | 정상, 주파수 | 선형; 비선형 B-H (정자기) | `magnetostatics3d`, `eddy_current3d` | `em.magnetostatics3d`, `em.eddy_current3d`, `em.moving_conductor3d` | 예 | [문서](packages/simcase/em_magnetic3d.md#검증) |
| 와전류와 직렬 임피던스 | 2D | 주파수 | 선형 | `eddy_current` | `em.eddy_current2d` | 예 | [문서](packages/galerkin/eddy_current.md#검증) |
| 회전체 위 코일 임피던스 | 축대칭 | 주파수 | 선형 | `eddy_current_axisymmetric` | `em.eddy_current_axisymmetric` | 아니요 | [문서](packages/galerkin/eddy_current_axisymmetric.md#검증) |
| 루프 전류의 인덕턴스 | 축대칭 | 정상 | 선형 | `axisymmetric_inductance` | Python만 | 아니요 | [문서](packages/galerkin/axisymmetric_inductance.md#검증) |
| 이미 구한 자기장의 철손 | 2D, 축대칭 | 후처리 | — | `core_loss` | Python만 | 아니요 | [문서](packages/galerkin/core_loss.md#검증) |
| 과도 와전류 | 2D | 과도 | 선형 | `transient_eddy_current` | `em.transient_eddy2d` | 예 | [문서](packages/galerkin/transient_eddy_current.md#검증) |
| 과도 와전류 | 3D | 과도 | 선형; 비선형 B-H | `transient_eddy_current3d` | `em.transient_eddy3d` | 아니요 | [문서](packages/simcase/em_transient_eddy3d.md#검증) |
| 전기 회로와 결합한 과도 와전류 | 2D, 축대칭 | 과도 | 선형 | `circuit_eddy_current` | Python만 | 아니요 | [문서](packages/galerkin/circuit_eddy_current.md#검증) |
| 전기 회로와 결합한 과도 와전류 | 3D | 과도 | 선형 | `circuit_eddy_current3d` | Python만 | 아니요 | [문서](packages/galerkin/circuit_eddy_current_3d.md#검증) |
| 회전각을 지정한 회전기 | 2D | 정상, 과도 | 선형 | `rotating_machine` | `em.rotating_machine2d`, `em.rotating_machine_static2d` | 예 | [문서](packages/galerkin/rotating_machine.md#검증) |
| 전기 회로와 결합한 회전기 | 2D | 과도 | 선형 | `circuit_rotating_machine` | Python만 | 아니요 | [문서](packages/galerkin/circuit_rotating_machine.md#검증) |
| 유도 가열 | 축대칭 | 주파수, 정상 | 선형 | `induction_heating` | `em.induction_heating_axisymmetric` | 예 | [문서](packages/galerkin/induction_heating.md#검증) |
| 유도 가열 | 3D | 주파수, 정상 | 선형; 비선형 k(T) | `induction_heating3d` | `em.induction_heating3d` | 예 | [문서](packages/galerkin/induction_heating_3d.md#검증) |
| 포트와 원거리장이 있는 3D 구동장 | 3D | 주파수 | 선형 | `maxwell3d`, `radiation3d` | `em.driven3d` | 예 | [문서](packages/galerkin/maxwell3d.md#검증) |
| 공동 고유모드(진공 또는 손실) | 3D | 모드 | 선형 | `cavity`, `material_cavity` | `em.cavity3d` | 아니요 | [문서](packages/galerkin/cavity3d_validation.md) |
| 회전체의 TM0 포트 | 축대칭 | 주파수 | 선형 | `axisymmetric_tm0` | `em.tm0_axisymmetric` | 아니요 | [문서](packages/galerkin/axisymmetric_tm0.md#검증) |
| **구조** | | | | | | | |
| 선형 탄성 | 2D | 정상 | 선형 | `elasticity` | `mechanics.elasticity2d` | 아니요 | [문서](packages/galerkin/elasticity2d_independent_validation.md) |
| 선형 탄성 적응 격자 세분 | 2D | 정상 | 선형 | `adaptive_elasticity` | Python만 | 아니요 | [문서](packages/galerkin/adaptive_elasticity.md#검증) |
| 선형 탄성 적응 격자 세분 | 3D | 정상 | 선형 | `adaptive_elasticity3d` | Python만 | 아니요 | [문서](packages/galerkin/adaptive_elasticity3d.md#검증) |
| 정상 열 후 열응력 | 2D | 정상 | 선형 | `thermal_mechanical`, `thermoelasticity` | `mechanics.thermoelastic2d` | 아니요 | [문서](packages/galerkin/thermal_mechanical_independent_validation.md) |
| 과도 열 후 준정적 응력 | 2D | 과도 | 선형 | `transient_thermal_mechanical` | Python만 | 아니요 | [문서](packages/galerkin/transient_thermal_mechanical.md#독립-검증-및-재현) |
| 선형 탄성, 등방·직교 이방 | 3D | 정상 | 선형 | `elasticity3d` | `mechanics.elasticity3d` | 예 | [문서](packages/simcase/mechanics_elasticity3d.md#검증) |
| 육면체 메시의 정상 열전도, 선형 탄성, 열응력, 고유진동수 | 3D | 정상, 모드 | 선형 | `hexahedra` | Python만 | 아니요 | [문서](packages/galerkin/hexahedra.md#검증) |
| 정상 열 후 열응력, 등방·직교 이방 | 3D | 정상 | 선형 | `thermoelasticity3d` | `mechanics.thermoelastic3d` | 예 | [문서](packages/simcase/mechanics_thermoelastic3d.md#검증) |
| 일반 이방 고체와 열팽창 | 3D | 정상 | 선형 | `anisotropic_material` | Python만 | 아니요 | [문서](packages/galerkin/anisotropic_elasticity3d.md#검증) |
| 수분 확산과 흡습 팽윤 응력 | 3D | 정상, 과도 | 선형 | `moisture3d` | `moisture.transient3d`, `mechanics.hygrothermal3d` | 예 | [문서](packages/simcase/moisture3d.md#검증) |
| 과도 열 후 준정적 응력 | 3D | 과도 | 선형 | `transient_thermoelasticity3d` | `mechanics.transient_thermoelastic3d` | 아니요 | [문서](packages/simcase/mechanics_transient_thermoelastic3d.md#검증) |
| 고유진동수와 모드 형상 | 3D | 모드 | 선형 | `structural_modes3d` | `mechanics.modes3d` | 예 | [문서](packages/simcase/mechanics_modes3d.md#검증) |
| 정적 하중을 받는 고유진동수 | 3D | 모드 | 선형 | `prestressed_modes3d` | `mechanics.prestressed_modes3d` | 예 | [문서](packages/simcase/mechanics_prestressed_modes3d.md#검증) |
| 정적 하중을 받는 조화 응답 | 3D | harmonic | 선형 | `prestressed_harmonic3d` | `mechanics.prestressed_harmonic3d` | 아니요 | [문서](packages/simcase/mechanics_prestressed_harmonic3d.md#검증) |
| 회전하는 고체: 모드, 캠벨 선도, 임계 속도 | 3D | 모드 | 선형 | `rotating_modes3d` | `mechanics.rotating_modes3d` | 예 | [문서](packages/simcase/mechanics_rotating_modes3d.md#검증) |
| 순환 대칭: 한 조각으로 푸는 바퀴 | 3D | 정상, static, 모드 | 선형 | `cyclic_symmetry3d` | `mechanics.cyclic_elasticity3d`, `mechanics.cyclic_modes3d` | 아니요 | [문서](packages/galerkin/cyclic_symmetry3d.md#검증) |
| 부분 모델: 거친 모델의 한 부분을 곱게 풀기 | 3D | 정상, static | 선형 | `submodel3d` | Python만 | 아니요 | [문서](packages/galerkin/submodel3d.md#검증) |
| 강제 조화 진동 | 3D | 주파수 | 선형 | `structural_harmonic3d` | `mechanics.harmonic3d` | 아니요 | [문서](packages/simcase/mechanics_harmonic3d.md#검증) |
| 과도 구조 동역학 | 3D | 과도 | 선형 | `structural_transient3d` | `mechanics.transient3d` | 아니요 | [문서](packages/simcase/mechanics_transient3d.md#검증) |
| 응답 스펙트럼 해석 | 3D | 모드 | 선형 | `response_spectrum3d` | `mechanics.response_spectrum3d` | 아니요 | [문서](packages/simcase/mechanics_response_spectrum3d.md#검증) |
| 축소한 부품을 결합한 모드(Craig–Bampton) | 3D | 모드 | 선형 | `substructuring3d` | Python만 | 아니요 | [문서](packages/galerkin/substructuring3d.md#검증) |
| 볼트 예하중, 강체 연결과 하중 분배, 점 스프링과 점질량 | 3D | 정상, 모드 | 선형 | `structural_connections3d` | `connections` | 아니요 | [문서](packages/simcase/mechanics_connections3d.md#검증) |
| 랜덤 기초 진동 | 3D | 주파수 | 선형 | `random_vibration3d` | `mechanics.random_vibration3d` | 아니요 | [문서](packages/simcase/mechanics_random_vibration3d.md#검증) |
| 진동하는 부품의 상태 공간 모델과 부품 결합 | 3D | 과도, 주파수 | 선형 | `structural_state_space3d` | `mechanics.state_space3d` | 아니요 | [문서](packages/simcase/state_space3d.md#검증) |
| 선형 좌굴 | 3D | 모드 | 선형 | `buckling3d` | `mechanics.buckling3d` | 아니요 | [문서](packages/simcase/mechanics_buckling3d.md#검증) |
| 소성 | 3D | 정상(하중 단계) | 비선형 | `plasticity3d` | `mechanics.plasticity3d` | 예 | [문서](packages/simcase/mechanics_plasticity3d.md#검증) |
| 금속의 반복 소성(Chaboche) | 3D | 정상(하중 단계) | 비선형 | `chaboche_plasticity3d` | `materials.*.back_stresses` | 아니요 | [문서](packages/galerkin/chaboche_plasticity3d.md#검증) |
| 흙·암석·콘크리트 소성(Drucker–Prager) | 3D | 정상(하중 단계) | 비선형 | `drucker_prager3d` | `materials.*.cohesion` | 아니요 | [문서](packages/galerkin/drucker_prager3d.md#검증) |
| 유한 변형 소성(J2) | 3D | 정상(하중 단계) | 비선형 | `finite_strain_plasticity3d` | `mechanics.finite_strain_plasticity3d` | 예 | [문서](packages/simcase/mechanics_finite_plasticity3d.md#검증) |
| 초탄성, 대변형 | 3D | 정상(하중 단계) | 비선형 | `hyperelasticity3d` | `mechanics.hyperelasticity3d` | 예 | [문서](packages/simcase/mechanics_hyperelasticity3d.md#검증) |
| 접촉(마찰 없음 또는 마찰) | 3D | 정상(하중 단계) | 비선형 | `contact3d`, `matched_contact3d` | `mechanics.contact3d` | 예 | [문서](packages/simcase/mechanics_contact3d.md#검증) |
| 접촉(마찰 없음 또는 마찰, 큰 미끄러짐) | 2D | 정상(하중 단계) | 비선형 | `contact2d` | `mechanics.contact2d` | 예 | [문서](packages/galerkin/contact2d.md#검증) |
| 크리프와 점소성(비공개 API) | 3D | 과도 | 비선형 | `_creep`, `_creep3d`, `_anand` (비공개) | Python만 | 아니요 | [문서](packages/galerkin/creep.md#검증) |
| 선형 점탄성(비공개 API) | 3D | 과도 | 선형 | `_viscoelastic3d` (비공개) | Python만 | 아니요 | [문서](packages/galerkin/viscoelastic.md#검증) |
| 응집 영역 박리 | 2D | 정상(하중 단계) | 비선형 | `cohesive_zone2d` | `mechanics.cohesive2d` | 아니요 | [문서](packages/simcase/mechanics_cohesive2d.md#검증) |
| 상장 취성 파괴(균열 경로 미지정) | 2D | 정상(하중 단계) | 비선형 | `phase_field_fracture2d` | `mechanics.phase_field_fracture2d` | 아니요 | [문서](packages/galerkin/phase_field_fracture2d.md#검증) |
| 3D 물체의 상장 취성 파괴(균열 경로 미지정) | 3D | 정상(하중 단계) | 비선형 | `phase_field_fracture3d` | `mechanics.phase_field_fracture3d` | 아니요 | [문서](packages/simcase/mechanics_phase_field_fracture3d.md#검증) |
| J2 소성과 결합한 상장 취성–연성 파괴(평면 변형) | 2D | 정상(하중 단계) | 비선형 | `phase_field_ductile2d` | Python만 | 아니요 | [문서](packages/galerkin/phase_field_ductile2d.md#검증) |
| 응집 영역 박리 | 3D | 정상(하중 단계) | 비선형 | `cohesive_zone3d` | `mechanics.cohesive3d` | 아니요 | [문서](packages/simcase/mechanics_cohesive3d.md#검증) |
| 균열 선단 J 적분과 응력 확대 계수 | 2D | 정상 | 선형 | `fracture` | `edge_crack` | 아니요 | [문서](packages/galerkin/fracture2d.md#검증) |
| 3D 균열 앞면의 J 적분과 응력 확대 계수 | 3D | 정상 | 선형 | `fracture3d` | `mechanics.crack3d` | 아니요 | [문서](packages/simcase/mechanics_crack3d.md#검증) |
| 피로 균열 진전 수명 | 후처리 | — | — | `crack_growth` | `results.crack_growth` | 아니요 | [문서](packages/simcase/crack_life.md#검증) |
| 하중 이력의 피로 수명 | 후처리 | — | — | `fatigue` | `results.fatigue` | 아니요 | [문서](packages/simcase/fatigue_life.md#검증) |
| 판과 쉘 | 2D 판, 3D 쉘 | 정상 | 선형 | `mindlin_plate`, `laminated_plate`, `shell` | `mechanics.plate2d`, `mechanics.shell3d` | 예 | [문서](packages/simcase/mechanics_shell.md#검증) |
| 복합재 적층판의 파손: 층 응력, 파손 기준, 층 강성 저감 | laminate section, 3D shell | 정상 | 비선형 (ply discount) | `laminate_failure` | `failure` | 아니요 | [문서](packages/galerkin/laminate_failure.md#검증) |
| 판과 쉘의 고유진동수 | 2D 판, 3D 쉘 | 모드 | 선형 | `plate_shell_modes` | `mechanics.plate_modes2d`, `mechanics.shell_modes3d` | 아니요 | [문서](packages/simcase/mechanics_shell_modes.md#검증) |
| 판과 쉘의 선형 좌굴 | 2D 판, 3D 쉘 | 모드 | 선형 | `plate_shell_buckling` | `mechanics.plate_buckling2d`, `mechanics.shell_buckling3d` | 아니요 | [문서](packages/simcase/mechanics_shell_modes.md#검증) |
| 큰 처짐의 쉘, 좌굴을 지나서 | 3D shell | 정상 | 비선형 (geometry) | `shell_path` | `mechanics.shell_large_displacement3d` | 예 | [문서](packages/galerkin/shell_path.md#검증) |
| 모드마다 파괴 에너지를 쓰는 복합재 적층판의 손상(균열 띠) | 3D shell, 2D laminate | 정상 | 비선형 (damage) | `laminate_crack_band` | `mechanics.laminate_damage2d` | 아니요 | [문서](packages/galerkin/laminate_crack_band.md#검증) |
| 골조와 트러스: 부재력, 모드, 좌굴 | 3D 보 | 정상, 모드 | 선형 | `frame3d` | `mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d` | 예 | [문서](packages/simcase/frame3d.md#검증) |
| 골조와 트러스: 큰 변위, 한계점, 분기점 | 3D 보 | 정상 | 비선형 (geometric) | `_frame3d_nonlinear` (비공개) | `mechanics.frame_large_displacement3d` | 예 | [문서](packages/simcase/frame_large_displacement3d.md#검증) |
| 위상 최적화(최소 컴플라이언스) | 2D | 정상 | 선형 상태 | `topology_optimization` | `mechanics.topology2d` | 예 | [문서](packages/simcase/mechanics_topology2d.md#검증) |
| 위상 최적화(최소 컴플라이언스) | 3D | 정상 | 선형 상태 | `topology_optimization3d` | `mechanics.topology3d` | 예 | [문서](packages/simcase/mechanics_topology3d.md#검증) |
| 양해법 동역학(유한 변형률) | 3D | 과도 | 비선형 | `explicit_dynamics3d` | `mechanics.explicit_dynamics3d` | 예 | [문서](packages/galerkin/explicit_dynamics3d.md#검증) |
| 준정적 다공탄성(Biot) | 2D | 과도 | 선형 | `poroelasticity` | `mechanics.poroelasticity2d` | 예 | [문서](packages/simcase/porous2d.md#검증) |
| 형상 미분 | 2D, 3D | 정상 | 선형 | `shape` | Python만 | 아니요 | [문서](packages/galerkin/shape_derivative.md#검증) |
| **음향** | | | | | | | |
| 음압과 음향 모드 | 3D | 주파수, 모드 | 선형 | `acoustics3d` | `acoustics.pressure3d`, `acoustics.modes3d` | 예 | [문서](packages/simcase/acoustics3d.md#검증) |
| 외부 방사와 산란(경계요소) | 3D | 주파수 | 선형 | `acoustics3d_boundary` | Python만 | 아니요 | [문서](packages/galerkin/acoustics3d_boundary.md#검증) |
| 열점성 음향(벽의 점성·열 손실) | 2D, 축대칭 | 주파수 | 선형 | `thermoviscous_acoustics` | `acoustics.thermoviscous2d` | 예 | [문서](packages/galerkin/thermoviscous_acoustics.md#검증) |
| 다공성 흡음재(등가 유체, 움직이는 골격(Biot)도) | 2D, 축대칭, 3D | 주파수 | 선형 | `porous_acoustics` | `acoustics.pressure3d`, `acoustics.thermoviscous2d` | 일부 | [문서](packages/galerkin/porous_acoustics.md#검증) |
| 타공판과 미세 타공판 | 2D, 축대칭, 3D | 주파수 | 선형 | `perforated_plates` | `acoustics.pressure3d`, `acoustics.thermoviscous2d` | 일부 | [문서](packages/galerkin/perforated_plates.md#검증) |
| 소음기와 덕트 부품: 덕트 모드 포트, 산란 행렬, 투과 손실 | 3D | 주파수 | 선형 | `acoustic_ports` | Python만 | 아니요 | [문서](packages/galerkin/acoustic_ports.md#검증) |
| 층상 흡음재와 벽: 각도, 확산 음장, 유한한 시편(닫힌 식) | layers; strip or rectangle | 주파수 | 선형 | `layered_acoustics` | Python만 | 아니요 | [문서](packages/galerkin/layered_acoustics.md#검증) |
| 진동음향(구조와 공기) | 3D | 주파수 | 선형 | `vibroacoustics3d` | `mechanics.vibroacoustic3d` | 아니요 | [문서](packages/simcase/mechanics_vibroacoustic3d.md#검증) |
| 무한 유체 속 고체의 진동 | 3D | 주파수 | 선형 | `vibroacoustics3d_exterior` | `mechanics.vibroacoustic_exterior3d` | 아니요 | [문서](packages/simcase/mechanics_vibroacoustic_exterior3d.md#검증) |
| **압전** | | | | | | | |
| 압전 | 2D | 정상 | 선형 | `piezoelectric` | Python만 | 아니요 | [문서](packages/galerkin/piezoelectric.md#검증) |
| 압전 | 3D | 정상, 모드, 주파수 | 선형 | `piezoelectric3d` | `piezoelectric.static3d`, `piezoelectric.modes3d`, `piezoelectric.harmonic3d` | 일부 | [문서](packages/galerkin/piezoelectric3d.md#검증) |
| **유체** | | | | | | | |
| Stokes와 Navier-Stokes 유동 | 2D | 정상 | 선형 (Stokes); 비선형 (Navier-Stokes) | `stokes`, `navier_stokes` | `flow.stokes2d`, `flow.navier_stokes2d` | 예 | [문서](packages/simcase/flow2d.md#검증2026-12-15) |
| Stokes와 Navier-Stokes 유동 | 3D | 정상 | 선형 (Stokes); 비선형 (Navier-Stokes) | `stokes3d`, `navier_stokes3d` | `flow.stokes3d`, `flow.navier_stokes3d` | 예 | [문서](packages/simcase/flow3d.md#검증2026-12-16) |
| 과도 Navier-Stokes 유동 | 2D | 과도 | 비선형 | `transient_navier_stokes` | `flow.transient_navier_stokes2d` | 예 | [문서](packages/simcase/transient_flow.md#검증) |
| 과도 Navier-Stokes 유동 | 3D | 과도 | 비선형 | `transient_navier_stokes3d` | `flow.transient_navier_stokes3d` | 아니요 | [문서](packages/simcase/transient_flow.md#검증) |
| 자기장 속 액체금속의 관로 유동 | 2D | 정상 | 선형 | `mhd_duct` | `flow.mhd_duct2d` | 아니요 | [문서](packages/galerkin/mhd_duct.md#검증) |
| 액체금속 관로의 온도, 수직 관로에서는 부력도 | 2D | 정상 | 선형 | `duct_heat`, `duct_buoyancy` | `thermal.mhd_duct2d` | 아니요 | [문서](packages/simcase/mhd_duct_heat2d.md#검증) |
| 자기장 속 액체금속 유동 | 2D | 정상 | 비선형 | `mhd` | `flow.mhd2d` | 아니요 | [문서](packages/galerkin/mhd.md#검증) |
| 자기장 속 액체금속 유동 | 3D | 정상 | 비선형 | `mhd3d` | `flow.mhd3d` | 아니요 | [문서](packages/galerkin/mhd.md#검증) |
| 비뉴턴 유동 | 2D | 정상 | 비선형 | `non_newtonian` | Python만 | 아니요 | [문서](packages/galerkin/non_newtonian.md#검증) |
| 점탄성 유동(Oldroyd-B, Giesekus) | 2D | 정상 | 비선형 | `viscoelastic_flow2d` | Python만 | 아니요 | [문서](packages/galerkin/viscoelastic_flow2d.md#검증) |
| 난류(RANS, Spalart-Allmaras)(실험적) | 2D | 정상 | 비선형 | `rans` | Python만 | 아니요 | [문서](packages/galerkin/rans.md#검증) |
| 난류(RANS, k-ω SST)(실험적) | 2D | 정상 | 비선형 | `rans_sst` | Python만 | 아니요 | [문서](packages/galerkin/rans_sst.md#검증) |
| 표면장력이 있는 2상 유동(레벨셋) | 2D | 과도 | 비선형 | `level_set` | Python만 | 아니요 | [문서](packages/galerkin/level_set.md#검증) |
| 다공성 매질의 Darcy 유동 | 2D | 정상, 과도 | 선형 | `porous_flow` | `flow.darcy2d`, `flow.darcy_transient2d` | 예 | [문서](packages/simcase/porous2d.md#검증) |
| 토양의 변포화 유동(Richards 방정식) | 2D | 정상, 과도 | 비선형 | `richards` | `flow.richards2d` | 아니요 | [문서](packages/galerkin/richards.md#검증) |
| 변포화 토양의 용질: 이류, 분산, 흡착, 붕괴 | 2D | 과도 | 선형 | `richards_solute` | Python만 | 아니요 | [문서](packages/galerkin/richards_solute.md#검증) |
| 토양의 변포화 유동(Richards 방정식) | 3D | 정상, 과도 | 비선형 | `richards3d` | Python만 | 아니요 | [문서](packages/galerkin/richards3d.md#검증) |
| 얇은 막 유동(Reynolds): 베어링, 기체 막, 압착막 | 2D | 정상, 과도, 주파수 | 선형; 비선형 | `thin_film` | `flow.thin_film2d` | 아니요 | [문서](packages/galerkin/thin_film.md#검증) |
| 탄성유체윤활: 선접촉(열 포함)과 점접촉 | 2D, 3D | 정상 | 비선형 | `elastohydrodynamic` | `mechanics.elastohydrodynamic_contact` | 아니요 | [문서](packages/galerkin/elastohydrodynamic.md#검증) |
| 유체-구조 연성 | 2D | 정상 | 비선형 | `fsi` | `fsi.steady2d`, `fsi.transient2d` | 아니요 | [문서](packages/galerkin/fsi.md#검증) |
| 유체-구조 연성 | 3D | 정상 | 비선형 | `fsi3d` | Python만 | 아니요 | [문서](packages/galerkin/fsi3d.md#검증) |
| 유체-구조 연성 | 3D | 과도 | 비선형 | `fsi3d_transient` | Python만 | 아니요 | [문서](packages/galerkin/fsi3d_transient.md#검증) |
| 압축성 비점성 유동(Euler 방정식) | 2D | 과도 | 비선형 | `compressible_flow` | `flow.compressible2d` | 아니요 | [문서](packages/galerkin/compressible_flow.md#검증) |
| 자연 대류(Boussinesq, 층류) | 2D | 정상 | 비선형 | `buoyant_flow` | `thermal.buoyant2d` | 아니요 | [문서](packages/simcase/buoyant_flow.md#검증) |
| 자연 대류(Boussinesq, 층류) | 2D | 과도 | 비선형 | `transient_buoyant_flow` | `thermal.transient_buoyant2d` | 아니요 | [문서](packages/simcase/transient_buoyant_flow.md#검증) |
| 기체 자연 대류(저마하, 가변 밀도, 층류) | 2D | 정상 | 비선형 | `low_mach_buoyant_flow` | `thermal.low_mach_buoyant2d` | 아니요 | [문서](packages/simcase/low_mach_buoyant_flow.md#검증) |
| 자연 대류(Boussinesq, 층류) | 3D | 정상 | 비선형 | `buoyant_flow3d` | `thermal.buoyant3d` | 아니요 | [문서](packages/simcase/buoyant_flow3d.md#검증) |
| **화학** | | | | | | | |
| 반응이 있는 희석 화학종의 수송 | 2D | 정상, 과도 | 비선형 | `species_transport` | `species.transport2d` | 예 | [문서](packages/galerkin/species_transport.md#검증) |
| 반응이 있는 희석 화학종의 수송 | 3D | 정상, 과도 | 비선형 | `species_transport3d` | Python만 | 아니요 | [문서](packages/galerkin/species_transport3d.md#검증) |
| 전류 분포(묽은 용액 수송, Butler-Volmer) | 2D | 정상, 과도 | 비선형 | `electrochemistry` | `electrochemistry.secondary2d`, `electrochemistry.tertiary2d` | 예 | [문서](packages/galerkin/electrochemistry.md#검증) |
| 리튬 이온 전지, 다공성 전극(P2D, 정전류 방전) | 1D | 과도 | 비선형 | `lithium_ion` | Python만 | 아니요 | [문서](packages/galerkin/lithium_ion.md#검증) |
| **일반** | | | | | | | |
| 약형식으로 정의한 사용자 PDE | 2D, 3D | 정상 | 선형 | `weak_form` | Python만 | 아니요 | [문서](packages/galerkin/weak_form.md#검증) |
<!-- capability-table:end -->

## 표에 없는 것

- Studio CAD 작업 공간의 study(치수 부품과 조립체의 정상·과도 열, 전기, 줄 가열, 구조, 열-구조,
  매개변수 스윕)는 여기가 아니라 [CAD 지원](packages/simcase/cad_support.md)에 있습니다.
  Studio 열은 JSON 문서를 실행하는 경로만 셉니다.
- 각 기능에는 경계 조건, 재료, 메시 크기 같은 한계가 더 있습니다. 행에 연결된 문서와, 문서
  유형이라면 [simcase가 지원하는 문서](packages/simcase/overview.md#지원하는-문서)의 항목을 읽으세요.
- 내보내기 형식은 [ParaView에서 보기](packages/simcase/overview.md#paraview로-보기)에 있습니다.

## meshloom이 필요한 3D 형상

Python 엔진은 사용자가 준 3D 메시에서 풉니다. JSON 문서와 Studio 모델은 먼저 메시를 만들고, 형상이 그
경로를 정합니다([메시 경로](packages/simcase/thermal_steady3d.md#메시-경로)).

- **평평한 층 한 벌**(구성 요소의 피처가 `layers` 하나뿐): 추가 메셔가 필요 없습니다.
- **그 밖의 모든 3D 형상**: 상자, 돌출, 원기둥, 구, 그리고 영역과 배경만으로 쓴 단순한 상자. 여기에는
  `meshloom`이 필요합니다. `pip install "openphysics[cad]"`가 Linux x86_64·aarch64, macOS arm64·x86_64, Windows x86_64용 휠로 설치합니다
  ([플랫폼과 빌드](packages/meshloom/overview.md#플랫폼과-빌드)). 없으면 `run`이 문서를 거부하고,
  `python -m simcase validate`는 원기둥과 구면 거부하고 그 밖의 형상이면 경고(`W-MESHER-MISSING`)합니다.

상자와 평평한 층으로 된 물체는 [`mesh.element_type`](packages/simcase/mechanics_elasticity3d.md)을 받는 유형에서 메셔 없이
육면체 격자로도 풉니다. 온도만 필요할 때도 됩니다. [회로 기판](packages/simcase/circuit_board_tutorial.md)을 보십시오.

단순한 상자는 층 하나로 쓸 수 있습니다.

```json
"background": {"material": null},
"features": [{"name": "stack", "type": "layers", "z0": 0,
              "layers": [{"name": "body", "thickness": 10, "material": "steel"}]}]
```

그러면 옆면 이름이 `x0`, `x1`, `y0`, `y1` 대신 `left`, `right`, `bottom`, `top`이 됩니다. `z0`과 `z1`은
그대로입니다.

`examples/simcase`의 문서 열 개에 meshloom이 필요합니다: `eddy_current_coaxial_line`, `em_driven3d_dielectric_slab`, `em_driven3d_inductive_window`, `em_driven3d_matched_layer`, `em_electrostatics3d_spherical_capacitor`, `finite_plasticity_cavity_block`, `induction_rod_in_solenoid`, `magnetostatics_iron_rod_in_solenoid`, `transient_eddy3d_coaxial_line_sine`, `transient_eddy3d_rod_step`.
Studio 라이브러리의 3D 열 카드 두 개(*Via in a layer stack*, *Copper via through a slab*)도 마찬가지입니다.
골조, 판, 쉘, 상자 공진기(`cavity_box`, `cavity_lossy_slab`)에는 필요 없습니다.

## 표를 최신으로 유지하는 방법

행은 `tools/capability_table.py`에 있습니다. 차원, 시간, 선형성 열은 손으로 적고, 나머지는 모두
코드와 대조합니다.

- `simcase.registry`에 등록된 문서 유형은 정확히 한 행에 있습니다.
- `galerkin`의 공개 모듈은 한 행에 있거나, 이유를 적은 기반 모듈 목록(메시, 조립, 해석기)에 있습니다.
- Studio 열은 Studio가 분기하는 실행 표에서 계산하며, Studio 소스에 이름이 나오지만 어느 실행 표에도
  없는 등록 문서 유형은 보고합니다.
- 검증 링크는 있는 문서와 제목을 가리킵니다.

```sh
python tools/capability_table.py --check   # 어긋남을 모두 나열하고, 있으면 종료 코드 1
python tools/capability_table.py --write   # 이 표와 요약을 다시 생성
```

CI가 점검을 실행합니다. 메시지마다 문서 유형이나 모듈, 그리고 고칠 `tools/capability_table.py`의 줄을 밝힙니다.
