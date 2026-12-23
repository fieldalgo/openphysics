# 검증·벤치마크

[English](../../../../validation/index.md) | **한국어**

[문서 홈](../index.md)

검증 기록은 기준해·고정 허용치·측정 범위에 대한 근거입니다. 특정 커밋의 통과 여부는
해당 커밋의 CI 로그와 artifact에서 확인하세요. 과거 기록이나 실행 계획은 현재 코드의
통과를 뜻하지 않으며, 자원 관측은 성능 보장이 아닙니다.

[등록 후 미충족 또는 판정 불가인 기준](registered-not-met.md)은 패키지 문서의 그런 항목을 절 링크와 함께
한곳에 모읍니다.

## galerkin 수용 검증·기준해

- [2D 탄성의 독립 수용 검증](../packages/galerkin/elasticity2d_independent_validation.md)
- [경계 traction의 독립 수용 검증](../packages/galerkin/elasticity_traction_independent_validation.md)
- [처방 온도장 기계단계의 독립 수용 검증](../packages/galerkin/prescribed_temperature_thermoelasticity_independent_validation.md)
- [공개 기준값 벤치마크: 바이메탈 띠, NAFEMS T4·LE1·LE10, Schäfer–Turek 2D-1, 측정 휨](../packages/galerkin/public_benchmarks.md)
- [Outward flux·Robin 열전도의 독립 수용 검증](../packages/galerkin/thermal_flux_robin_independent_validation.md)
- [정상 열전도 독립 수용 검증](../packages/galerkin/thermal_independent_validation.md)
- [정상 열전도 → 기계 workflow 독립 수용](../packages/galerkin/thermal_mechanical_independent_validation.md)
- [처방 온도 열탄성 traction 독립 수용](../packages/galerkin/thermoelastic_traction_independent_validation.md)
- [비정상 열전도 독립 수용 검증](../packages/galerkin/transient_heat_independent_validation.md)
- [과도 열전도 검증 계약](../packages/galerkin/transient_heat_validation.md)

## simcase 수용 검증·기준해

- [CAD 면 추적 수용 기준(사전 등록)](../packages/simcase/cad_face_tracking_acceptance.md)
- [CAD 매개변수 모델링 수용 기준(사전 등록)](../packages/simcase/cad_parametric_acceptance.md)
- [CAD 해석용 메시와 정상 열해석 수용 기준(사전 등록)](../packages/simcase/cad_analysis_acceptance.md)
- [CAD 부품 모델링과 STEP 수용 기준(사전 등록)](../packages/simcase/cad_part_acceptance.md)
- [CAD 과도 열과 줄 발열 수용 기준(사전 등록)](../packages/simcase/cad_physics_acceptance.md)
- [CAD 선형 구조와 열응력 수용 기준(사전 등록)](../packages/simcase/cad_structure_acceptance.md)
- [CAD 연성 물리 수용 기준(사전 등록)](../packages/simcase/cad_coupling_acceptance.md)
- [CAD 매개변수 훑기, 비교, 내보내기 수용 기준(사전 등록)](../packages/simcase/cad_sweep_acceptance.md)
- [CAD 조립체 수용 기준(사전 등록)](../packages/simcase/cad_assembly_acceptance.md)
- [CAD 스터디별 메시와 장 전달 수용 기준(사전 등록)](../packages/simcase/cad_transfer_acceptance.md)
- [CAD 정리와 영역 수용 기준(사전 등록)](../packages/simcase/cad_cleanup_acceptance.md)
- [CAD 2차 요소 수용 기준(사전 등록)](../packages/simcase/cad_order2_acceptance.md)
- [CAD 경고 붙은 가져오기와 접합면 응력 수용 기준(사전 등록)](../packages/simcase/cad_warning_joint_acceptance.md)
- [CAD 큰 모델 부분 재계산 수용 기준(사전 등록)](../packages/simcase/cad_partial_acceptance.md)
- [정상 열전도 경계 headless 독립 수용](../packages/simcase/steady_boundary_independent_validation.md)
- [정상열 Studio 독립 검증](../packages/simcase/studio_thermal_independent_validation.md)
- [과도 Studio 독립 수용](../packages/simcase/studio_transient_thermal_independent_validation.md)
- [Headless 열전도 문서의 독립 검증](../packages/simcase/thermal_simcase_independent_validation.md)

## 최근 계약에 포함된 검증 근거

- [2D 정상 전기전도](../packages/galerkin/electric_steady2d.md)
- [정상 Joule heating](../packages/galerkin/joule_heating.md)
- [온도 의존 정상 Joule heating](../packages/galerkin/temperature_joule_heating.md)
- [모드 복소 좌표](../packages/galerkin/modal_coordinates.md)
- [흡수 도파관 모드](../packages/simcase/lossy_modes.md)
- [PML·누설·일정 반경 모드](../packages/simcase/pml_modes.md)

## 메시 생성 계획

- [사전 등록 검증 계획: 3D 사면체 메시 생성](../packages/meshine/validation3d.md)
- [meshloom 수용 기록](../packages/meshloom/acceptance.md): 계획을 행마다 판정

## 과거 공동·단계별 기록

- [진공 PEC 직육면체 공진기 독립 검증 계획](../packages/galerkin/cavity3d_validation.md)
- [교대 Kuhn 공진기 mesh의 독립 검증](../packages/galerkin/cavity3d_alternating_validation.md)
- [직육면체 PEC 111 doublet: 부호 있는 평균 수렴 진단](../packages/galerkin/cavity3d_convergence_diagnosis.md)
- [galerkin 단계별 검증 결과(2026-09-05)](../packages/galerkin/milestone_validation.md)

## 외부 기준해와 저장값

- [레퍼런스 도구 비교](../reference-comparisons.md)
- [저장 레퍼런스 값](../stored-reference-values.md)

## 벤치마크와 자원 관측

- [벡터 모드 성능 측정](../benchmark_vector.md)
- [3D PEC 공진기의 시간·메모리 측정](../benchmark_cavity.md)
- [정상·과도 열전도 시간 측정](../benchmark_thermal.md)
- [탄성과 열탄성 workflow 시간 측정](../benchmark_elasticity.md)
- [전기 전도와 Joule 가열 시간 측정](../benchmark_electric.md)
- [미분 비용 측정](../benchmark_derivatives.md)
- [Transient Studio 자원 관측기](../transient_resource_probe.md)
- [영역 Studio 자원 관측](../region_resource_probe.md)

## 내 모델로 확장하기

- [인과적 거칠기: 독립 스펙트럼 적분·R/L 수렴](../packages/sipi/roughness.md#검증과-한계)

- [내 계산의 수렴 확인하기](convergence.md)

- [슬래브 해석해로 도파로 검증하기](slab-tutorial.md)

- [전송선 네트워크 해석식·독립 도구 검증](../packages/sipi/network_validation.md)
- [상관 공차 분석과 고정 피치 샘플링](../packages/sipi/study.md)
- [사다리꼴 도체·평탄 코팅 계약과 검증](../packages/sipi/manufacturing_sections.md)
- [분산 유전체: 해석식·독립 도구·메시 검증](../packages/sipi/dielectrics.md#검증과-재현)

- [도체 확산: Bessel/DC 해, 메시·영역 수렴, 독립 조립](../packages/sipi/conductor_diffusion.md#검증과-제한)

[동일 기하 유한 금속·유전체 DC/AC RLGC와 버전 JSON](../packages/sipi/volume_line.md).

[Touchstone 입력과 명시적 네트워크 비교](../packages/sipi/touchstone.md).

- [종단 네트워크: 독립 회로·모드 검증](../packages/sipi/termination.md)

- [회로 입력 저장: 형상/네트워크·소스·부하·누화](../packages/sipi/circuit_document.md)
