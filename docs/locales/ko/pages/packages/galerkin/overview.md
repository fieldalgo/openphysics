# galerkin — OpenPhysics 유한요소 해석 엔진

[English](../../../../../packages/galerkin/overview.md) | **한국어**

[전체 문서 색인](https://github.com/fieldalgo/openphysics/blob/main/docs/locales/ko/pages/index.md)

해석해 검증을 먼저 수행하는 방식으로 개발한 순수 Python(numpy + scipy.sparse) 유한요소 솔버
엔진입니다. 2D 전자기, 3D 공진기 고유모드, 정상·과도 2D 열전도, 정적 2D 탄성과 단방향
열전도→기계 workflow를 다룹니다. 실행 의존성은 numpy와 scipy뿐입니다.

## 해석할 수 있는 문제

각 독립 하위 모듈은 명시적으로 import합니다. 계약 문서는 단위·입력·결과·한계를 정의하고,
검증 보고는 독립 기준해와 고정 허용치를 기록합니다.

| 문제 | 진입점 | 계약·검증 | 예제 |
|---|---|---|---|
| 흡수 경계 또는 원통형 PML을 쓰는 2D 정전기·주파수 영역 파동 | 내부 `galerkin.kernels`(`radial_pml_coeffs`, `assemble_stiffness`, `solve_dirichlet`) | [단계별 검증 결과](milestone_validation.md) | `examples/galerkin/coax_convergence.py`, `examples/galerkin/cylinder_scattering_pml.py` |
| 절점 집합 도체·자유 전하·절연 외부 경계의 2D 정전기; 에너지·전하 경로로 검사한 Maxwell 정전용량 행렬, 실수 또는 손실 복소 유전율 | `solve_electrostatics`, `capacitance_matrix` | [계약과 기준](electrostatics.md) | — |
| (r, z) 메시의 축대칭 정전기: 전체 회전의 전하(C), 에너지(J), 정전용량 행렬(F); 축에는 조건이 필요 없음 | `solve_electrostatics(..., coordinate_system="axisymmetric")` → `AxisymmetricElectrostaticsResult`, `capacitance_matrix(..., coordinate_system="axisymmetric")` | [계약과 검증](electrostatics_axisymmetric.md) | — |
| 개방 공간의 축대칭 정전기: 구면 또는 반구면(절연 또는 접지 평면)의 정확한 Dirichlet-to-Neumann 사상, 무한대에서 `V -> 0` | `solve_electrostatics(..., open_boundary=tag)`, `capacitance_matrix(..., open_boundary=tag)` | [계약과 검증](electrostatics_open_boundary.md) | — |
| (r, z) 평면 안 전류(비아 barrel, 판, 동축 귀환)의 축대칭 인덕턴스: `H_phi = psi/r`, 전류 없는 영역은 정확, 도체는 직류 P1 `H_phi` 또는 완전 도체; 인덕턴스(H)와 직류 저항(Ohm) | `galerkin.axisymmetric_inductance.solve_axisymmetric_inductance` → `AxisymmetricInductanceResult` | [계약과 검증](axisymmetric_inductance.md) | — |
| 주파수 영역 축대칭 TM0 장: 동축·반경 포트와 열린 구면(정확한 다중극 경계)의 S 파라미터, 손실 영역, exp(−iωt); 2 pi r 측도의 변 요소 위 E | `galerkin.axisymmetric_tm0.solve_axisymmetric_tm0` → `AxisymmetricTM0Result` | [계약과 검증](axisymmetric_tm0.md) | — |
| 평면·축대칭·개방 공간의 2차(P2) 정전기: 경계가 직선이면 정전용량이 4차로 수렴 | `solve_electrostatics(..., element_order=2)`, `capacitance_matrix(..., element_order=2)` | [계약과 관측 차수](electrostatics_p2.md) | — |
| 평면·축대칭 2차(P2) 정상 열, 직선 변 또는 원을 따라 곡선(등매개): 곡선 경계에서 L2 3차, H1 2차 | `solve_steady_heat(..., element_order=2, curved_edges=...)` | [계약과 검증](thermal_p2.md) | — |
| 평면변형률·평면응력 2차(P2) 평면 탄성, 직선 변 또는 원을 따라 곡선(등매개): 곡선 경계에서 L2 3차, H1 2차(Lamé, Kirsch, 제조해) | `solve_elasticity(..., element_order=2, curved_edges=...)` | [계약과 검증](elasticity_p2.md) | — |
| 약형식으로 쓰는 사용자 정의 선형 PDE: 삼각형·사면체의 P1/P2 스칼라·벡터장, 질량, 텐서 확산, 이류, 반응, Neumann/Robin과 Dirichlet 값, 직접 또는 AMG 풀이 | `galerkin.weak_form.FunctionSpace`, `solve`, `assemble_matrix`, `assemble_vector` | [계약과 검증](weak_form.md) | — |
| P1 사면체 기반 3D 정전기: 노드 집합 도체, C 단위 전하, J 단위 에너지, 에너지 경로와 전하 경로로 확인하는 F 단위 Maxwell 정전용량 행렬, 실수 또는 손실 있는 복소 유전율 | `galerkin.electrostatics3d.solve_electrostatics_3d`, `capacitance_matrix_3d` | [계약과 검증](electrostatics_3d.md) | — |
| 개방 공간의 3D 정전기: 메시가 구면에서 끝나고 Kelvin 변환한 상 공이 바깥을 정확히 담당, 무한대에서 `V -> 0`, 무한원 전하 보고 | `galerkin.electrostatics3d_open.solve_electrostatics_3d_open`, `capacitance_matrix_3d_open`, `kelvin_image_mesh` | [계약과 검증](electrostatics_3d_open.md) | — |
| 가상 일로 구하는 도체와 강체 유전체의 정전기력: 물체마다의 힘과 절점력; 평면, 축대칭(P1, P2, 곡선 P2), 3D(P1) | `galerkin.electrostatic_force.solve_electrostatic_force`, `solve_electrostatic_force_3d` | [계약과 검증](electrostatic_force.md) | — |
| 2D 정전 구동: 탄성 전극과 간극 전기장의 연성, 풀인을 지나는 전압–변위 곡선, 고정 전압에서의 안정성과 고유진동수 | `galerkin.electrostatic_actuation.solve_electrostatic_actuation_2d`, `electrostatic_actuation_path_2d`, `solve_electrostatic_actuation_modes_2d` | [계약과 검증](electrostatic_actuation.md) | — |
| 준정전 해석, 2D(평면, 축대칭)와 3D: 전도와 분극을 함께. 전압 계단 뒤의 전위·계면 전하·나른 전하, 또는 한 주파수의 어드미턴스 행렬과 손실. 금속과 절연체의 전도도 비는 얼마든 됨 | `galerkin.electroquasistatic.solve_transient_electroquasistatic`, `solve_harmonic_electroquasistatic`, `admittance_matrix`; `galerkin.electroquasistatic3d`에 `_3d`를 붙인 같은 함수 | [계약과 검증](electroquasistatic.md) | — |
| 단단한 구조의 3D 정전 구동, 균일한 초기응력: 풀인을 지나는 전압–변위 곡선, 쓸 수 있는 한계, 고정 전압에서의 고유진동수; 표면 잔물결은 판정하지 않음 | `galerkin.electrostatic_actuation3d.solve_electrostatic_actuation_3d`, `electrostatic_actuation_path_3d`, `solve_electrostatic_actuation_modes_3d` | [계약과 검증](electrostatic_actuation3d.md) | — |
| 2D 선형 정자기, 평면 `A_z`(깊이 1 m당)와 축대칭 `A_phi`(전체 회전): `B`, `H`, 에너지, 에너지·쇄교 자속 두 경로로 확인한 인덕턴스 행렬; 자속 벽, 자기 벽, 영역별 `mu_r`; Newton으로 푸는 비선형 B-H 곡선과 증분 인덕턴스 | `galerkin.magnetostatics.solve_magnetostatics`, `inductance_matrix`, `incremental_inductance_matrix` | [계약과 검증](magnetostatics.md) | — |
| Taylor–Hood(P2–P1) 삼각형 위 2D 정상 Stokes 유동, 깊이 1 m당: 속도, 압력, 유량, 벽 전단, 점성 소산; 속도 고정, traction(무응력, 압력 출구), 영역 점도 | `galerkin.stokes.solve_stokes` | [계약과 검증](stokes.md) | — |
| Taylor–Hood(P2–P1) 사면체 위 3D 정상 Stokes 유동: 속도, 압력, 유량, 벽 전단, 점성 소산; 성분별 속도 고정(slip 벽), traction, 영역 점도 | `galerkin.stokes3d.solve_stokes_3d` | [계약과 검증](stokes3d.md) | — |
| Taylor–Hood(P2–P1) 사면체 위 3D 과도 비압축성 Navier–Stokes 유동: 후진 Euler 한 단계 뒤 BDF2, 단계마다 정확 Jacobian Newton, 시간 의존 경계·하중, 일관 반력으로 구한 벽 힘 | `galerkin.transient_navier_stokes3d.solve_transient_navier_stokes_3d` | [계약과 검증](transient_navier_stokes3d.md) | — |
| 주어진 3D 장 속 입자(한 방향): 전기장·자기장 속 전하(Boris 단계), Stokes·Schiller–Naumann 항력과 중력·부력·전기력을 받는 유동 속 작은 구. 벽에서 멈춤·반사·유출 | `galerkin.particle_tracing.trace_charged_particles_3d`, `trace_drag_particles_3d` | [계약, 검증, 한계](particle_tracing.md) | — |
| 굴절률이 주어진 3D 영역 속 기하광학 광선: 직선 또는 분포 매질의 곡선, 굴절, 전반사, 거울, 삼각형·매끈한·정확한 법선, 광로 길이(세기와 회절 없음) | `galerkin.ray_tracing.trace_rays_3d` | [계약, 검증, 한계](ray_tracing.md) | — |
| Taylor–Hood(P2–P1) 삼각형 위 2D 정상 비압축성 Navier–Stokes 유동, 깊이 1 m당: Picard 뒤 정확 Jacobian Newton, Stokes와 같은 경계·결과, 잔차 이력; 초기 속도로 이어 풀기 | `galerkin.navier_stokes.solve_navier_stokes` | [계약과 검증](navier_stokes.md) | — |
| Taylor–Hood(P2–P1) 삼각형 위 2D 정상 비뉴턴(일반화 뉴턴) 유동, 깊이 1 m당: 영역별 멱법칙, Carreau, Carreau–Yasuda, Cross, 정칙화한 Bingham·Herschel–Bulkley 법칙, 주어진 온도에 대한 Arrhenius 이동; 점성의 정확한 도함수를 쓴 Newton, 선탐색, 이어 풀기; 전단율, 점성, 항복 지도 | `galerkin.non_newtonian.solve_non_newtonian_flow` | [계약과 검증](non_newtonian.md) | — |
| Taylor–Hood(P2–P1) 삼각형 위 2D 정상 점탄성 유동(Oldroyd-B, Giesekus), 깊이 1 m당: 로그 형상 텐서 응력(SUPG를 쓴 P1), DEVSS-G, 선탐색과 완화 시간 이어 풀기를 쓴 정확한 Newton, 높은 바이센베르크 수 문제를 밝히는 거부; 형상 텐서, 고분자 응력, 제1 법선 응력 차, 끌림 | `galerkin.viscoelastic_flow2d.solve_viscoelastic_flow` | [계약과 검증](viscoelastic_flow2d.md) | — |
| Taylor–Hood(P2–P1)와 P2 ν̃ 삼각형 위 Spalart–Allmaras 모델(SA-neg, noft2)의 2D 정상 비압축성 RANS, 깊이 1 m당: 메트릭 텐서 SUPG와 기울기 도약 벌칙, 의사 과도 연속법 Newton, 정확한 벽 거리, 벽 전단과 c_f. 실험적: 난류 평판은 수렴하지만 c_f가 아직 등록한 2 % 안으로 격자 수렴하지 않음 | `galerkin.rans.solve_rans_spalart_allmaras_2d` | [계약과 검증](rans.md) | — |
| 같은 요소 위 Menter k-ω SST 모델(SSTm, 1994)의 2D 정상 비압축성 RANS, 미지수 g = ω^(−1/2), 깊이 1 m당. 실험적: 알맞은 출발점에서 평판의 c_f가 공개값과 0.6 % 안에서 같음, 박리 유동은 없음 | `galerkin.rans_sst.solve_rans_k_omega_sst_2d` | [계약과 검증](rans_sst.md) | — |
| 2D 유체–구조 연성, 깊이 1 m당: 변형된 유체 영역의 Taylor–Hood 유동과 평면 변형 St. Venant–Kirchhoff 고체(P2, total Lagrangian)를 분할 Dirichlet–Neumann 반복으로 연성; 정상은 Aitken 완화(Turek–Hron FSI1 벤치마크), 비정상은 BDF2 ALE 유동, Newmark 고체, IQN-ILS(가장 성긴 격자의 FSI3) | `galerkin.fsi.solve_fsi_steady_2d`, `solve_transient_fsi_2d`, `solve_st_venant_kirchhoff_2d` | [계약과 검증](fsi.md) | — |
| 2D 정상 층류 자연 대류(Boussinesq), 깊이 1 m당: 유체 영역의 Taylor–Hood 유동과 유체·고체 영역의 P2 온도를 중력 이어 풀기가 있는 Newton으로 함께 풂; 옆면을 데운 정사각 공동 Ra 1e3–1e6; 온도에 따른 점성과 열전도율을 법칙으로(`galerkin.property_laws`: Sutherland, 일반 법칙, physmat 표) | `galerkin.buoyant_flow.solve_buoyant_flow` | [계약과 검증](buoyant_flow.md) | — |
| 2D 과도 층류 자연 대류(Boussinesq), 깊이 1 m당: 정상 엔진의 이산화에 시간은 후진 Euler 뒤 BDF2, 단계마다 정확 Jacobian Newton, 시간에 따른 경계 자료와 열원, BDF2를 이어 가는 재시작, 단계마다 탐침과 열률 | `galerkin.transient_buoyant_flow.solve_transient_buoyant_flow` | [계약과 검증](transient_buoyant_flow.md) | — |
| 2D 정상 층류의 가변 밀도 이상기체 자연 대류(저마하), 깊이 1 m당: rho = P/(R T), 닫힌 유체 부분마다 질량으로 정하거나 주는(환기) 열역학적 압력 하나, 고체 전도가 있는 Taylor–Hood 유동과 P2 온도, 테두리 압력 미지수가 있는 전체 Newton과 중력 이어 풀기; ε 0.6의 Le Quéré 외(2005) 공동 | `galerkin.low_mach_buoyant_flow.solve_low_mach_buoyant_flow` | [계약과 검증](low_mach_buoyant_flow.md) | — |
| Taylor–Hood(P2–P1) 사면체 위 3D 정상 비압축성 Navier–Stokes 유동: Picard 뒤 정확 Jacobian Newton, 3D Stokes와 같은 경계·결과, 잔차 이력; 초기 속도로 이어 풀기 | `galerkin.navier_stokes3d.solve_navier_stokes_3d` | [계약과 검증](navier_stokes3d.md) | — |
| 3D 정상 유체–구조 연성: 변형된 유체 영역의 Taylor–Hood 유동과 초탄성 고체(기본값 St. Venant–Kirchhoff; P2, total Lagrangian)를 IQN-ILS 또는 Aitken의 분할 Dirichlet–Neumann 반복으로 연성; 전달은 경계면 꼭짓점의 선형 보간과 그 전치; 돌출한 Turek–Hron FSI1 판재와 덕트 속 Richter 판 | `galerkin.fsi3d.solve_fsi_steady_3d`, `fluid_boundary_force_3d` | [계약과 검증](fsi3d.md) | — |
| 3D 비정상 유체–구조 연성: 움직이는 유체 격자(임의 Lagrange–Euler) 위 BDF2 Taylor–Hood 유동과 동적 St. Venant–Kirchhoff 고체(P2; Newmark 또는 일반화 알파)를 IQN-ILS 또는 Aitken의 분할 Dirichlet–Neumann 반복과 재시작으로 연성; 같은 자리 절점 전달 또는 직선 경계면 묶기; 닫힌 형식 대비 마개 기둥 | `galerkin.fsi3d_transient.solve_transient_fsi_3d`, `solve_st_venant_kirchhoff_dynamic_3d` | [계약과 검증](fsi3d_transient.md) | — |
| 가로 자기장 속 액체금속이 임의 단면의 관로를 흐르는 완전 발달 층류(저자기 레이놀즈수): 속도, 전위, 전류; 절연·얇은 전도·완전 전도 벽; Hartmann 층과 측벽층에 맞춘 격자와 경고 | `galerkin.mhd_duct.solve_mhd_duct` | [계약과 검증](mhd_duct.md) | — |
| 액체금속 관로의 온도(완전히 발달한 것과 입구에서부터). 유동이 내는 줄·점성 발열과 고체 벽 포함: 혼합 평균보다 높은 벽 온도, Nusselt 수, 관로를 따른 상승. 같은 열을 공액 열전달의 열원으로도 줌 | `galerkin.duct_heat.solve_duct_heat`, `solve_duct_heat_entry` | [계약과 검증](duct_heat.md) | — |
| 횡자기장 속의 가열되는 수직 관로에서 완전히 발달한 액체금속 유동. 속도·전위·온도를 함께 풂; 가열에 막히는 유동의 해가 하나가 아니게 되는 가열, 절반이나 사분의 일에서도 전체 관로의 값 | `galerkin.duct_buoyancy.solve_buoyant_mhd_duct` | [계약과 검증](duct_buoyancy.md) | — |
| 주어진 자기장 속 액체금속의 정상 층류(저자기 레이놀즈수), 2D와 3D: Taylor–Hood 속도·압력을 셀마다 보존되는 전류와 함께 풂; 절연·얇은 전도·완전 전도 벽; 직접 풀이, 3D의 Hartmann 수는 수십 정도 | `galerkin.mhd.solve_mhd_flow`, `galerkin.mhd3d.solve_mhd_flow_3d` | [계약과 검증](mhd.md) | — |
| 3D 정상 층류 자연 대류(Boussinesq): 사면체 위 유체 영역의 Taylor–Hood 유동과 유체·고체 영역의 P2 온도를 중력 이어 풀기가 있는 Newton으로 함께 풂; 희소 LU 또는 블록 Gauss–Seidel 전처리 FGMRES | `galerkin.buoyant_flow3d.solve_buoyant_flow_3d` | [계약과 검증](buoyant_flow3d.md) | — |
| 3D 정상 공액 열전달: P1·P2 사면체 위에서 고체와 유체 영역을 함께 지나는 열의 대류–확산, 주어진 속도(유체 부분 메시의 3D Navier–Stokes·Stokes 결과, 배열 또는 호출 가능 객체), SUPG 또는 순수 Galerkin 형식, 엔탈피 유량과 열률 항등식 | `galerkin.conjugate_heat3d.solve_conjugate_heat_3d` | [계약과 검증](conjugate_heat3d.md) | — |
| P1·P2 삼각형 위 2D 평면 변형률 선형 정적 압전, 깊이 1 m당: 변위, 전위, 응력(평면 밖 `sigma_zz` 포함), 전기장과 전기 변위, 전극 전하와 부유 전극 전위; 재료 (1, 3) 평면의 전체 Voigt `c^E`, `e`, `eps^S` 입력 | `galerkin.piezoelectric.solve_piezoelectric` | [계약과 검증](piezoelectric.md) | — |
| P1·P2 사면체 위 3D 선형 정적 압전: 변위, 전위, 응력, 전기장과 전기 변위, 전극 전하와 부유 전극 전위; 메시 축의 완전 이방성 Voigt `c^E`, `e`, `eps^S` 입력; 단락·개방 전극의 고유 진동수와 무손실 조화 응답 | `galerkin.piezoelectric3d.solve_piezoelectric_3d`, `solve_piezoelectric_modes_3d`, `solve_piezoelectric_harmonic_3d` | [계약과 검증](piezoelectric3d.md) | — |
| Taylor–Hood(P2–P1) 삼각형 위 2D 과도 비압축성 Navier–Stokes 유동, 깊이 1 m당: 후진 Euler 한 단계 뒤 BDF2, 단계마다 정확 Jacobian Newton, 시간 의존 경계·하중 | `galerkin.transient_navier_stokes.solve_transient_navier_stokes` | [계약과 검증](transient_navier_stokes.md) | — |
| 움직이는 격자 위의 2D 과도 Navier–Stokes 유동(임의 라그랑주–오일러, 비보존형), 깊이 1 m당: 절점값과 절점 위치의 BDF2, 새 형상에서의 행렬; 이산 잔차로 얻는 과도 벽 힘; 평면 변형 St. Venant–Kirchhoff 동역학(Newmark 평균 가속도) | `galerkin.transient_navier_stokes.solve_transient_navier_stokes(mesh_displacement=...)`, `galerkin.fsi.fluid_boundary_force_history`, `galerkin.fsi.solve_st_venant_kirchhoff_dynamic_2d` | [계약과 검증](ale_navier_stokes.md) | — |
| 2D level set과 표면장력이 있는 2상 유동: P2 level set 이류(SUPG, Crank–Nicolson), 선택적 면적 보정이 있는 기하 재거리화, 상에 따른 밀도·점성의 Taylor–Hood 유동, 매끈한 델타 Laplace–Beltrami 표면장력, 중력과 미끄럼 벽; 기포 면적·무게중심·상승 속도·원형도 | `galerkin.level_set.advect_level_set`, `redistance_level_set`, `solve_two_phase_flow` | [계약과 검증](level_set.md) | — |
| 희석 전해질의 2D 전기화학 전류 분포, 깊이 1 m당: 1차·2차(옴 전해질, Butler–Volmer 또는 선형화 반응)와 3차(전기중성 Nernst–Planck 또는 지지 전해질 확산; 반응 차수, bulk·농도·플럭스 경계, 정상 또는 후진 Euler); 다공성 전극(부피 반응이 있는 고체상, 기공률과 유효 수송); 주어진 속도의 대류(셀 Péclet ≤ 1, 안정화 없음); Newton을 쓰는 P1, 잔차에서 얻는 전류 | `galerkin.electrochemistry.solve_secondary_current_distribution`, `solve_tertiary_current_distribution` | [계약과 검증](electrochemistry.md) | — |
| 다공성 전극(P2D, Doyle–Fuller–Newman) 모형의 리튬 이온 전지, 전극 넓이당: x와 각 구형 입자에서 P1, 농후 용액 전해질(κ(c), D_e(c), 열역학 인자), 입자 표면의 대칭 Butler–Volmer, 정전류 방전 또는 휴지와 위치를 찾는 전압 차단, 전압 단계 추정이 있는 후진 Euler; 시험용으로 지어낸 매개변수 집합만 | `galerkin.lithium_ion.solve_constant_current_discharge` | [계약과 검증](lithium_ion.md) | — |
| P1 삼각형 위 2D 정상 반도체 drift–diffusion, 깊이 1 m당: Poisson과 전자·정공 연속식, Scharfetter–Gummel 흐름의 box 방법, Boltzmann 통계, SRH와 Auger 재결합, ohmic 접촉과 절연체 위 게이트, 평형 후 Newton 또는 Gummel 바이어스 램프; 전위, 운반자, 준페르미 전위, 접촉 전류. 강한 반전은 1e-3 V에 계면 셀 약 0.1 nm가 필요하고, 작은 역방향 전류는 반올림에 묶임 | `galerkin.semiconductor.solve_drift_diffusion` | [계약과 검증](semiconductor.md) | — |
| 희석 화학종의 질량작용 반응 2D 수송, 깊이 1 m당: 스칼라·텐서·영역별 확산; 주어진 속도 또는 Stokes·Navier–Stokes 결과에 의한 이류; Arrhenius 속도 상수, 명시 차수, 표면 반응, 물질 전달, 원소 수지와 단방향 반응열; 정상(Newton) 또는 과도(TR-BDF2, 고정 또는 오차 제어 스텝); 선택적 SUPG; 잔차에서 얻는 수지를 쓰는 P1 | `galerkin.species_transport.solve_species_transport` | [계약과 검증](species_transport.md) | — |
| 사면체 위 희석 화학종의 질량작용 반응 3D 수송: 2D 엔진의 레코드, 반응 속도, Newton, TR-BDF2, SUPG, 수지; 스칼라·텐서·영역별 확산; 주어진 속도 또는 Stokes3D·Navier–Stokes3D 결과에 의한 이류; 직접 또는 GMRES-ILU 선형 풀이; P1, 합계 | `galerkin.species_transport3d.solve_species_transport_3d` | [계약과 검증](species_transport3d.md) | — |
| 삼각형 위 이상기체의 2D 압축성 유동, 비점성(Euler) 또는 층류(Navier–Stokes), 깊이 1 m당 또는 축대칭: 셀 중심 유한체적(DG0)과 HLLC/HLLE 플럭스·카벙클 대책, 제한된 최소제곱 재구성, SSP-RK3; 초음속·아음속 유입·유출, 미끄럼 벽과 주기 쌍; 양성을 잃으면 자르지 않고 거부 | `galerkin.compressible_flow.solve_compressible_flow_2d` | [계약과 검증](compressible_flow.md) | — |
| 2D 정상 공액 열전달, 깊이 1 m당: P1·P2 삼각형 위에서 고체와 유체 영역을 함께 지나는 열의 대류–확산, 주어진 속도(유체 부분 메시의 Navier–Stokes·Stokes 결과, 배열 또는 호출 가능 객체), SUPG 또는 순수 Galerkin 형식, 엔탈피 유량과 열률 항등식 | `galerkin.conjugate_heat.solve_conjugate_heat` | [계약과 검증](conjugate_heat.md) | — |
| 2D 과도 공액 열전달, 깊이 1 m당: 같은 고체·유체 영역을 시간에 따라, P1·P2, 일관된 질량 항이 있는 SUPG; TR-BDF2(고정 또는 오차 제어 단계) 또는 후진 오일러; 정상 유동 결과, 과도 Navier–Stokes 결과(시간 보간), 시간의 속도 호출 가능 객체, 또는 영역마다 하나; 시간에 따라 바뀌는 하중; 단계와 실행의 열 수지 | `galerkin.transient_conjugate_heat.solve_transient_conjugate_heat` | [계약과 검증](transient_conjugate_heat.md) | — |
| 주어진 RANS 유동 속 2D 정상 난류 강제 대류, 깊이 1 m당: 난류 전도도 c_p μ_t / Pr_t(상수 Pr_t)를 더한 복합 열전달 방정식, P1·P2, 전도도 기울기 항을 넣은 SUPG, 벽 열유속과 y⁺ 확인. 실험적: 검증 평판에서 Stanton 수와 유사 인자가 등록 범위 밖(가장 고운 메시에서 3–7 % 높음) | `galerkin.turbulent_heat.solve_turbulent_heat_2d` | [계약과 검증](turbulent_heat.md) | — |
| 2D 다공성 매질의 다르시 유동, 깊이 1 m당: P1·P2 삼각형 위의 정상·과도(BE, BDF2) 간극수압, 영역별 비등방 투수율, 중력, 태그별 유량과 유체 수지 | `galerkin.porous_flow.solve_darcy`, `solve_transient_darcy` | [계약과 검증](porous_flow.md) | — |
| 2D 변포화 유동(Richards 방정식), 깊이 1 m당: P1 삼각형 위의 과도(후진 오일러, 혼합형)·정상 압력 수두, 영역별 van Genuchten–Mualem·Gardner 토양, 지정 수두, 유속, 자유 배수, 침출면, 질량 수지 | `galerkin.richards.solve_richards`, `solve_steady_richards` | [계약과 검증](richards.md) | — |
| 3D 변포화 유동(Richards 방정식), 총량: P1 사면체 위의 과도·정상 압력 수두, 2D 엔진의 토양·경계 조건·규칙; 대기 경계와 수위는 아직 없음 | `galerkin.richards3d.solve_richards_3d`, `solve_steady_richards_3d` | [계약과 검증](richards3d.md) | — |
| Reynolds 방정식의 얇은 막: 질량을 보존하는(JFO) 또는 Swift–Stieber 공동 조건의 액체 베어링, 정상과 과도; 미끄럼이 있는 기체 막; 조화 압착막(MEMS 판의 강성과 감쇠); 얇은 막 가정이 깨질 때의 경고 | `galerkin.thin_film.solve_liquid_film`, `solve_transient_liquid_film`, `solve_gas_film`, `solve_squeeze_film` | [계약과 검증](thin_film.md) | — |
| 선접촉의 탄성유체윤활, 깊이 1 m당: 정한 하중에서 두 탄성 원통 사이의 막, 스파이크가 있는 압력, 출구, 마찰; Barus·Roelands 점성, Dowson–Higginson 밀도; 정상, 등온, 매끄러운 표면 | `galerkin.elastohydrodynamic.solve_line_contact` | [계약과 검증](elastohydrodynamic.md) | — |
| 열을 함께 푸는 선접촉의 탄성유체윤활, 깊이 1 m당: 전단과 압축이 만드는 기름막과 두 벽의 온도, 점성·막·마찰에 주는 영향; 정상, 뉴턴 유체, 매끄러운 표면 | `galerkin.elastohydrodynamic.solve_thermal_line_contact` | [계약과 검증](thermal_elastohydrodynamic.md) | — |
| 원형·타원 점접촉의 탄성유체윤활: 정한 힘에서 두 탄성체 사이의 막, 압력, 마찰; 같은 기름 법칙; 정상, 등온, 매끄러운 표면 | `galerkin.elastohydrodynamic.solve_point_contact` | [계약과 검증](elastohydrodynamic_point.md) | — |
| 2D 준정적 다공 탄성(Biot), 평면 변형: Taylor–Hood P2/P1, 완전 결합 BE·BDF2 단계, 반력, 유효·전응력, 유체·힘 수지; Terzaghi, Mandel–Cryer, 비배수 극한 | `galerkin.poroelasticity.solve_poroelasticity` | [계약과 검증](poroelasticity.md) | — |
| 2D 평면 시간 조화 와전류(자기준정적 `A_z`, 깊이 1 m당): 긴 도체의 주파수별 직렬 임피던스 행렬 `Z' = R' - i omega L'`(표피·근접 효과), 도체 전류 밀도, 손실, 에너지; 자속 벽 또는 귀로 도체; 선택적 균일 외부장 | `galerkin.eddy_current.impedance_matrix`, `solve_eddy_current` | [계약과 검증](eddy_current.md) | — |
| 최저차 Nédélec 사면체 위 3D 선형 정자기(공개 SI 표면이 들어오기 전까지 내부 모듈): 트리–코트리 게이지, 자속 벽과 자기 벽, 영역별 `mu_r`, 직류 전도(단자 또는 고리 절단면)나 `curl(Pi T)`로 만든 발산 0 원천, 쇄교·에너지 두 경로로 확인한 H 단위 인덕턴스 행렬 | `galerkin.magnetostatics3d.solve_magnetostatics_3d`, `inductance_matrix_3d` | [계약과 검증](magnetostatics_3d.md) | — |
| 최저차 Nédélec 사면체 위 3D 시간 조화 와전류(A*–V; 내부 모듈, `exp(+j omega t)`): 전압 구동 고체 도체나 인가 벽 장, 임피던스 행렬 `Z = R + j omega L`, 손실과 B; 게이지 트리는 공기만 지남 | `galerkin.eddy_current3d.solve_eddy_current_3d` | [계약과 검증](eddy_current_3d.md) | — |
| 최저차 Nédélec 사면체 위 3D 과도(시간 영역) 와전류(A*; 내부 모듈): 정지 상태에서 BDF2 또는 후진 Euler, 전압·전류 구동 고체 도체, 저항을 가진 전류·전압 구동 연선 코일, 시간에 따라 바뀌는 벽 장; 장·전류·전압·손실·에너지 시계열 | `galerkin.transient_eddy_current3d.solve_transient_eddy_current_3d` | [계약과 검증](transient_eddy_current_3d.md) | — |
| 축대칭 시간 조화 와전류(`A_phi`, 전체 회전): 도체 판·원통·고리 위 동축 감은 선 코일의 임피던스 행렬 `Z = R - i omega L`, 유도 전류 밀도, 손실, 에너지; 선택적 균일 축방향 외부장 | `galerkin.eddy_current_axisymmetric.coil_impedance_matrix`, `solve_axisymmetric_eddy_current` | [계약과 검증](eddy_current_axisymmetric.md) | — |
| 3D 과도 와전류와 함께 푸는 집중 소자 회로(R, L, C, 전원, 다이오드, 시각이 정해진 스위치; 내부 모듈): Nédélec 엔진의 연선 코일과 고체 도체 | `galerkin.circuit_eddy_current3d.solve_circuit_eddy_current_3d` | [계약과 검증](circuit_eddy_current_3d.md) | — |
| 2D 과도(시간 영역) 와전류, 평면 `A_z`와 축대칭 `A_phi`: 정지 상태에서 BDF2 또는 후진 Euler, 시간 변화 자속벽과 전류·전압 구동 평면 도체, 권선 저항을 가진 전류·전압 구동 권선 코일; 장·전류·전압·손실·에너지 시계열 | `galerkin.transient_eddy_current.solve_transient_eddy_current`, `solve_transient_axisymmetric_eddy_current` | [계약과 검증](transient_eddy_current.md) | — |
| 2D 과도 와전류와 함께 푸는 집중 소자 회로(R, L, C, 전압원, 전류원): 길이를 가진 평면 권선과 고체 도체, 축대칭 코일; 소자별 전류·전압·전력·에너지 시계열 | `galerkin.circuit_eddy_current.Circuit`, `solve_circuit_eddy_current`, `solve_circuit_axisymmetric_eddy_current` | [계약과 검증](circuit_eddy_current.md) | — |
| 2D 회전기: 미끄럼 원에서 만나는 회전자·고정자 메시(고정 걸음 회전), 선형 철, 영구 자석, 전류·전압 구동 권선과 고체 도체; Arkkio 토크·쇄교 자속·역기전력·코깅 스윕 | `galerkin.rotating_machine.solve_rotating_machine`, `solve_rotating_machine_static` | [계약과 검증](rotating_machine.md) | — |
| 2D 회전기와 함께 푸는 집중 소자 회로(R, L, C, 전원, 다이오드, 시각이 정해진 스위치): 정류기, 구형파 구동, 단락환이 있는 농형 회전자; 토크와 모든 회로 값의 시계열 | `galerkin.circuit_rotating_machine.solve_circuit_rotating_machine` | [계약과 검증](circuit_rotating_machine.md) | — |
| 축대칭 유도 가열(단방향, 정상): 와전류 손실 밀도를 같은 메시의 축대칭 정상 열 요소 열원으로 | `galerkin.induction_heating.solve_steady_induction_heat` | [계약과 검증](induction_heating.md) | — |
| 3D 유도 가열(단방향, 또는 Picard로 sigma(T)): 3D 와전류 풀이의 정확한 요소 손실 밀도를 같은 사면체의 3D 정상 열 열원으로; 총 손실과 영역별 손실 | `galerkin.induction_heating3d.solve_steady_induction_heat_3d`, `solve_steady_temperature_induction_heat_3d`, `induction_loss_density_3d`, `induction_flux_density_3d`, `induction_port_impedance_3d` | [계약과 검증](induction_heating_3d.md) | — |
| 도파로 차단 모드와 유전체 도파 모드: 스칼라 P1, 혼합 Nédélec/절점 전체 벡터 | `solve_waveguide_modes`(SI, exp(−iωt); `ModalPML`, `Bend`) → `WaveguideModes`; 커널 `galerkin.kernels.solve_modes` | [도파관 정식화](waveguide_formulation.md), [고유공간 신뢰성](eigenspace_reliability.md), [단계별 검증 결과](milestone_validation.md) | `examples/galerkin/fiber_modes.py`, `examples/galerkin/waveguide_modes.py` |
| 벡터·스칼라 모드의 전력(Faraday 경로 Poynting 적분), 장 중첩, 정규화, 결합 효율, 구속 계수, 유효 면적 | `mode_power`, `cross_power`, `field_overlap`, `mode_coupling_efficiency`, `mode_confinement_factor`, `mode_effective_area`(SI, exp(−iωt)); `galerkin.kernels`의 `galerkin.mode_overlap` 커널(`vector_power`, `normalize_vector`, 스칼라 쌍) | [계약과 검증](mode_overlap.md) | — |
| 변형된 단면의 응력-광학(광탄성) 모드: 요소 변형률장에서 등방성 p11, p12 | `galerkin.stress_optic.solve_stress_optic_modes`, `photoelastic_permittivity`(SI, exp(−iωt)) → (T, 3, 3) 유전율을 가진 `WaveguideModes` | [계약과 검증](stress_optic_modes.md) | — |
| 3D 진공 직육면체 PEC 공진기 고유모드, SI 주파수와 원시 변 장 | `solve_cavity_box` | [공진기 API](cavity_solver.md) | `examples/galerkin/cavity_modes.py` |
| 외부 사면체 메시(meshine, gmshio)의 3D 진공 PEC 공진기, 고른 면 태그에 PEC | `solve_cavity` | [공진기 API, 외부 메시](cavity_solver.md#외부-메시), [메시 형식](mesh3d_format.md) | — |
| 손실 유전·자성 직육면체 영역과 유한 전도도 벽을 갖는 3D 직육면체 공진기: 복소 주파수와 Q | `solve_material_cavity_box` | [재료 공진기](material_cavity.md) | — |
| 영역별 손실 재료와 면 태그별 PEC·임피던스 벽을 갖는 외부 메시의 3D 공진기 | `solve_material_cavity` | [재료 공진기, 외부 메시](material_cavity.md#외부-메시) | — |
| 1차·2차 Nédélec 사면체의 구동 3D 시간 조화 전기장: S 매개변수를 주는 직사각 TE10 포트, 1차 흡수 면, 영역별 손실 유전율 | `galerkin.maxwell3d.solve_time_harmonic_electric_field_3d`, `scattering_matrix_3d` | [계약과 검증](maxwell3d.md) | — |
| 닫힌 면의 등가 전류로 구한 3D Whitney 장의 방사장: 원거리장 패턴 E_θ·E_φ, 방사 전력, 지향성, 지정 거리의 자유 공간 전계; 모서리 인가 전류 구동 | `galerkin.radiation3d.far_field_pattern_3d`, `radiated_electric_field_3d`, `solve_edge_current_3d` | [계약과 검증](radiation3d.md) | — |
| 사면체 메시의 정상 3D 열전도, 영역별 열전도율, 외부 열유속·대류 및 유한한 열접촉 | `galerkin.thermal3d.solve_steady_heat_3d` | [계약과 검증](thermal3d.md) | — |
| 시간 구간별 발열과 유한한 열접촉을 적용하는 3D 과도 열전도 | `galerkin.transient_heat3d.solve_transient_heat_3d` | [입력과 열수지](transient_heat3d.md) | — |
| 메시가 생기기 전 시간 격자에서 3D 과도 열 풀이의 분해 횟수 | `galerkin.transient_heat3d.transient_heat_3d_factorization_plan` | [구간 길이별 분해](transient_heat3d.md) | — |
| 3D 정상 열전 냉각과 발전: 제베크·펠티에·톰슨 효과, 온도 의존 전도도와 제베크 계수, 전압·전류 단자와 외부 저항 | `galerkin.thermoelectric3d.solve_steady_thermoelectric_3d` | [계약과 검증](thermoelectric3d.md) | — |
| 3D 과도 열전 해석(펄스 초냉각): 후진 오일러, 시간에 따른 전류와 전압, 접촉 저항 | `galerkin.transient_thermoelectric3d.solve_transient_thermoelectric_3d` | [과도](thermoelectric3d.md#과도) | — |
| 온도 의존 전도도와 정전압을 사용하는 3D 과도 줄 발열 | `galerkin.transient_joule_heat3d.solve_transient_joule_heat_3d` | [입력과 에너지 수지](transient_joule_heat3d.md) | — |
| 온도 의존 전도도의 정상 3D 줄 발열, 완화 Picard | `galerkin.steady_joule_heat3d.solve_steady_temperature_joule_heat_3d` | [계약](steady_joule_heat3d.md) | — |
| 등방성 정상 2D 열전도, Dirichlet·단열 경계 | `galerkin.thermal.solve_steady_heat` | [계약](thermal_steady2d.md), [검증](thermal_independent_validation.md) | [thermal_steady2d.py](../../../../../../examples/galerkin/thermal_steady2d.py) |
| 정상 2D 전기전도: 등방 영역별 전기전도도, 전압·전류·절연 변과 명시적 Neumann 기준 전위, V·E·J와 요소별 Joule 발열 | `galerkin.electric.solve_steady_electric` | [계약과 검증](electric_steady2d.md) | [electric_steady2d.py](../../../../../../examples/galerkin/electric_steady2d.py) |
| 면 태그 전위 단자, 절연, 요소별 줄 발열을 지원하는 3D 정상 직류 전기전도 | `galerkin.electric3d.solve_steady_electric_3d` | [계약과 검증](electric_steady3d.md) | [3D 직류 전기 → 열 → 열탄성](electrothermomechanical_3d.md) |
| 같은 메시의 정상 전기→열 단방향 연성 | `galerkin.joule_heating.solve_steady_joule_heat` | [API·단위·검증](joule_heating.md) | [joule_heating.py](../../../../../../examples/galerkin/joule_heating.py) |
| 온도 의존 정상 Joule heating: 유효 범위가 있는 등방 σ(T)를 완화 Picard 또는 Newton으로 | `galerkin.temperature_joule_heating.solve_temperature_joule_heat`, `ConductivityModel` | [계약과 검증](temperature_joule_heating.md) | [temperature_joule_heating.py](../../../../../../examples/galerkin/temperature_joule_heating.py) |
| 정상 열전도의 처방 경계 열유속(내향)과 Robin 대류 | `galerkin.thermal.solve_steady_heat` | [계약](thermal_flux_robin.md), [검증](thermal_flux_robin_independent_validation.md) | [thermal_flux_robin.py](../../../../../../examples/galerkin/thermal_flux_robin.py) |
| 정상·과도 2D 열전도(평면·축대칭)와 정상·과도 3D 열전도의 주변으로의 표면 복사 emissivity sigma (T^4 - T_amb^4), 같은 변·면의 대류와 함께, 정확한 접선의 Newton | `solve_steady_heat(..., radiation=)`, `solve_transient_heat(..., radiation=)`, `solve_steady_heat_3d(..., radiation=)`, `solve_transient_heat_3d(..., radiation=)` | [계약과 검증](thermal_radiation.md) | — |
| 정상 2D(평면·축대칭)와 정상 3D 열전도의 온도 의존 계수 자연 대류 h0 \|T − T_amb\|^n(기본 n = 1/4), 단독 또는 같은 변·면의 복사·대류와 함께, 정확한 접선의 Newton | `solve_steady_heat(..., natural_convection=)`, `solve_steady_heat_3d(..., natural_convection=)` | [계약과 검증](thermal_radiation.md#자연-대류-ht-정상-2d) | — |
| 2D 평면 정상 열전도의 회색 확산면 사이 복사 교환: 가림을 포함한 시야 인자(교차 줄, 조각별 Gauss), radiosity, 주변으로 닫는 열린 함체; 정확한 접선의 Newton | `solve_steady_heat(..., enclosure_radiation=)`, `enclosure_view_factors` | [계약과 검증](enclosure_radiation.md) | — |
| 흡수·방출·산란하는 회색 매질의 열복사, 평면 2D 정상: P1 근사 또는 구분종좌표(불연속 1차 요소), 회색 벽, 복사 평형 또는 주어진 온도, Newton으로 전도와 연성; 굴절률 1 | `galerkin.participating_radiation.solve_radiative_transfer`, `solve_conduction_radiation` | [계약과 검증](participating_radiation.md) | — |
| 3D 정상 열전도의 회색 확산면 사이 복사 교환: 정확한 점-다각형 인자와 광선 가림의 시야 인자, radiosity, 주변으로 닫는 열린 함체; 정확한 접선의 Newton | `solve_steady_heat_3d(..., enclosure_radiation=)`, `enclosure_view_factors_3d` | [계약과 검증](enclosure_radiation_3d.md) | — |
| 정상 2D 열전도(평면·축대칭)와 정상 3D 열전도의 온도 의존 열전도도 k(T), 복사·자연 대류와 함께도; 정확한 접선의 Newton | `solve_steady_heat(..., thermal_conductivity=ThermalConductivityModel(...))` | [계약과 검증](thermal_nonlinear_conductivity.md) | — |
| JAX·PyTorch에서 재료·열원·경계값에 대한 미분: 정상·과도 열, 정상 전기 전도, 탄성, 열탄성, 도파관 고유값과 필드, 길이에 대한 PEC 상자 공진 | JAX·PyTorch 입력을 준 `solve_steady_heat`, `solve_steady_electric`, `solve_transient_heat`, `solve_elasticity`, `solve_thermoelasticity`, `solve_waveguide_modes`(커널 `galerkin.kernels.solve_modes`, 필드는 `eval_edge_field`로), `solve_cavity_box` | [계약과 검증](differentiation.md) | — |
| 정상 열·정상 전기 전도·선형 탄성·열탄성·과도 열(Cartesian과 축대칭)·3D 정상 열·도파관 모드의 형상 미분: 설계 변수가 메시를 움직임(X₀ + t·W), 경계 속도의 조화 확장, 정확한 요소 뒤집힘 구간 | `galerkin.shape.MeshMotion`과 `solve_steady_heat(..., motion=)`·`solve_steady_electric(..., motion=)`·`solve_elasticity(..., motion=)`·`solve_thermoelasticity(..., motion=)`·`solve_steady_thermoelasticity(..., motion=)`·`solve_transient_heat(..., motion=)`·`solve_waveguide_modes(..., motion=)`(겹친 모드: `galerkin.waveguide.degenerate_branch_derivatives`), `extend_velocity`, `admissible_interval` | [계약과 검증](shape_derivative.md) | — |
| 과도 2D 열전도: 고정 P1·일관 질량·후진 Euler, 시간변 Dirichlet, 단열과 시간에 무관한 경계 열유속/대류 | `galerkin.transient_heat.solve_transient_heat` | [계약](transient_heat.md), [검증](transient_heat_validation.md), [독립 검증](transient_heat_independent_validation.md) | [transient_heat_convergence.py](../../../../../../examples/galerkin/transient_heat_convergence.py) |
| 고체–액체 상변화가 있는 과도 2D 열전도(엔탈피법, 녹는 온도 또는 mushy 구간의 잠열; 1D는 한 칸 띠); 비활성 또는 녹는 여러 재료 영역, 상마다 k(T) 표 | `galerkin.phase_change.solve_phase_change_heat`, `solve_phase_change_heat_regions` | [계약과 검증](phase_change.md) | — |
| P1 사면체에서 고체–액체 상변화가 있는 과도 3D 열전도(엔탈피법, k(T) 표가 있는 재료 영역, 열유속·대류·표면 복사; 자유 노드 10,000개 초과에서 반복법 Newton 방향) | `galerkin.phase_change3d.solve_phase_change_heat_3d` | [계약과 검증](phase_change3d.md) | — |
| 정적 2D 선형탄성, 평면응력 또는 평면변형률 | `galerkin.elasticity.solve_elasticity` | [계약](elasticity2d.md), [검증](elasticity2d_independent_validation.md) | [elasticity2d.py](../../../../../../examples/galerkin/elasticity2d.py) |
| 정적 3D 선형탄성 | `galerkin.elasticity3d.solve_elasticity_3d` | [계약과 검증](elasticity3d.md) | |
| 시간 조화 3D 음향: 압력 응답(압력·법선 속도·임피던스 면, 선택적 직교 PML 상자)과 공동 모드, P1·P2 사면체 | `galerkin.acoustics3d.solve_acoustic_pressure_3d`(`PMLBox`), `solve_acoustic_modes_3d` | [계약과 검증](acoustics3d.md) | |
| 닫힌 표면 메시만으로 푸는 무한 공간의 3D 외부 음향: 방사와 평면파 산란, 표면과 바깥 점의 음압, 원거리 진폭, 방사 파워(P1 갈레르킨 경계요소, 밀집 행렬) | `galerkin.acoustics3d_boundary.solve_acoustic_exterior_3d`(`ClosedSurface3D`, `PlaneWave`) | [계약과 검증](acoustics3d_boundary.md) | |
| 벽의 점성·열 손실이 있는 기체 속 시간 조화 소리, 평면 또는 축대칭: 선형화한 Navier–Stokes·연속·에너지 식, 또는 경계층 벽 조건을 둔 Helmholtz 식 | `galerkin.thermoviscous_acoustics.solve_thermoviscous_acoustics`, `solve_boundary_layer_acoustics` | [계약과 검증](thermoviscous_acoustics.md) | |
| 3D·평면·축대칭 음향 솔버의 메시 영역에 등가 유체로 넣는 다공성 흡음재: Delany–Bazley–Miki, Johnson–Champoux–Allard, Lafarge, 무른 골격 | `galerkin.porous_acoustics.JohnsonChampouxAllard`, `DelanyBazleyMiki` | [계약과 검증](porous_acoustics.md) | |
| 평면 음향 솔버에서 골격이 움직이는 다공성 흡음재(Biot): 공진하는 단단한 폼, 흡음재에 붙인 필름, 진동하는 벽 | `galerkin.porous_acoustics.MovingFrame`, `solve_boundary_layer_acoustics(..., bonded_walls=, sliding_walls=, surface_mass_density=)` | [계약과 검증](moving_frame.md) | |
| 평면·축대칭·3D 음압 솔버의 기체 안에 놓는 타공판과 미세 타공판, 또는 임피던스가 주어진 얇은 층. 구멍 끝의 마찰과 질량 포함 | `galerkin.perforated_plates.PerforatedPlate` | [계약과 검증](perforated_plates.md) | |
| 소음기와 덕트 부품의 산란 행렬과 투과 손실. 차단 주파수 위에서도, 단면이 바뀌는 자리에서도 모든 모양의 소리를 내보내는 포트 | `galerkin.acoustic_ports.solve_acoustic_ports_3d` | [계약과 검증](acoustic_ports.md) | |
| 다공성 층, 기체 틈, 천, 판을 평평하게 겹친 것을 메시 없이 계산. 각도별·확산 음장의 흡음률과 투과 손실, 유한한 시편의 흡음률 | `galerkin.layered_acoustics` | [계약과 검증](layered_acoustics.md) | |
| 단단한 바닥에 묻히거나 놓인 임의 모양의 흡음재 시편. 평면파와 확산 음장에서 3D 메시로 풂 | `galerkin.acoustics3d.solve_acoustic_sample_3d` | [계약과 검증](acoustic_sample3d.md) | |
| 고체 메시만으로 푸는 무한 유체 속 3D 탄성체의 진동(양방향 연성): 변위, 젖은 면의 음압, 주위의 소리, 파워 수지; P1·P2 사면체 | `galerkin.vibroacoustics3d_exterior.solve_vibroacoustic_exterior_3d` | [계약과 검증](vibroacoustics3d_exterior.md) | |
| 시간 조화 3D 음향–구조 연성: 한 일치 메시에서 탄성 고체와 음향 유체를 결합(변위와 압력, 접촉면 결합, Rayleigh 감쇠, 구조·음향 면 조건)과 연성 모드, P1·P2 사면체 | `galerkin.vibroacoustics3d.solve_vibroacoustic_3d`, `solve_vibroacoustic_modes_3d` | [계약과 검증](vibroacoustics3d.md) | |
| 3D 고체 사이의 선형 탄성 접합 | `interface_normal_stiffness`, `interface_tangential_stiffness` | [강성과 접합력](elastic_interface3d.md) | [탄성 접합 히터](../../../../../../examples/galerkin/elastic_interface_heater_3d.py) |
| 셀마다 8 또는 27절점인 육면체 메시: 정상 열, 등방성 선형 탄성, 열응력, 고유진동수, 굽힘과 거의 비압축 재료 포함 | `galerkin.hexahedra.solve_elasticity_hex_3d`, `solve_steady_heat_hex_3d`, `solve_thermoelasticity_hex_3d`, `solve_structural_modes_hex_3d` | [메시 형식, 요소, 검증](hexahedra.md) | — |
| 3D 고체의 2차 사면체 | `QuadraticMesh3D.from_mesh` | [변위·접합면 모멘트](quadratic_elasticity3d.md) | [히터 가열과 냉각](../../../../../../examples/galerkin/elastic_interface_heater_3d.py) |
| 3D 고체 내부의 임의 평면 단면 | `section_resultant` | [축력·전단·굽힘·비틀림](solid_section3d.md) | [히터의 자유물체 하중](../../../../../../examples/galerkin/elastic_interface_heater_3d.py) |
| 가늘거나 얇은 3D 고체의 굽힘에 사면체가 모자라거나 너무 긴지 | `galerkin.slender_solid3d.slender_solids` | [규칙, 측정, 놓치는 것](slender_solid3d.md) | |
| 3D 구조 고유진동 | `galerkin.structural_modes3d.solve_structural_modes_3d` | [계약과 외팔보 검증](structural_modes3d.md) | |
| 3D Craig–Bampton 부분구조법: 부품을 인터페이스와 몇 개의 모드로 줄여 배치하고 잇기, 강체 운동과 힌지 포함 | `galerkin.substructuring3d.reduce_substructure_3d`, `solve_assembled_modes_3d` | [계약, 검증, 한계](substructuring3d.md) | |
| 3D 순환 대칭: 한 조각으로 푸는 바퀴의 정적 해, 모드, 정상 열전도 | `galerkin.cyclic_symmetry3d.solve_cyclic_elasticity_3d`, `solve_cyclic_modes_3d`, `solve_cyclic_steady_heat_3d` | [사용법과 한계](cyclic_symmetry3d.md) | |
| 3D 부분 모델: 거친 전체 해로 푸는 고운 조각, 탄성과 정상 열전도 | `galerkin.submodel3d.solve_submodel_elasticity_3d`, `solve_submodel_steady_heat_3d` | [사용법과 한계](submodel3d.md) | |
| 3D 구조물을 힘과 움직임에 이름이 있는 상태 공간 모델로, 부품 결합 | `galerkin.structural_state_space3d.reduce_structure_3d`, `join_state_space` | [사용법, 검증, 한계](structural_state_space3d.md) | — |
| 상태 공간 모델을 NumPy·MATLAB 파일과 FMI 3.0 또는 2.0 FMU로 | `galerkin.state_space_export.save_state_space`, `load_state_space`, `export_fmu` | [사용법, 검증, 한계](state_space_export.md) | — |
| 정적 하중을 받는 3D 고유진동수 | `galerkin.prestressed_modes3d.solve_prestressed_modes_3d` | [사용법과 검증](prestressed_modes3d.md) | |
| 정적 하중을 받는 3D 조화 응답 | `galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d` | [사용법과 검증](prestressed_harmonic3d.md) | |
| 회전하는 3D 고체: 모드, 캠벨 선도, 임계 속도(회전 좌표계) | `galerkin.rotating_modes3d.solve_rotating_modes_3d`, `campbell_diagram_3d`, `critical_speeds_3d` | [사용법과 검증](rotating_modes3d.md) | |
| 3D 고체의 볼트 예하중, 강체 연결(RBE2)과 하중 분배(RBE3), 점 스프링, 점질량 | `galerkin.structural_connections3d.solve_connected_elasticity_3d`, `solve_connected_modes_3d` | [계약, 검증, 한계](structural_connections3d.md) | [볼트 이음](../../../../../../examples/galerkin/bolted_joint_3d.py) |
| 3D 구조 강제진동 | `galerkin.structural_harmonic3d.solve_structural_harmonic_3d` | [사용법과 검증](structural_harmonic3d.md) | |
| 이미 구한 2D·축대칭 자기장의 철손(후처리): 정현파는 Steinmetz, 주기 파형은 작은 루프를 나누는 iGSE, 히스테리시스·고전·초과로 나누는 Bertotti 분리, 영역 합계. 장에 되먹임 없음 | `galerkin.core_loss.sinusoidal_core_loss`, `waveform_core_loss`, `core_loss_total`, `SteinmetzLoss`, `BertottiLoss` | [계약·검증·한계](core_loss.md) | — |
| 응력·소성 변형률 이력의 피로 수명(후처리): rainflow 세기(ASTM E1049 3점), Basquin S–N 또는 Coffin–Manson 저주기 손상과 Miner 합, Goodman·Gerber·SWT 평균 응력 보정, 응력 텐서의 부호 있는 스칼라 축약 | `galerkin.fatigue.rainflow_count`, `basquin_damage`, `coffin_manson_damage`, `equivalent_stress` | [계약, 검증, 한계](fatigue.md) | — |
| 메시의 슬릿으로 준 평면 3D 균열의 앞면을 따른 J 적분과 K_I·K_II·K_III, P1·P2 사면체 | `galerkin.fracture3d.crack_front_integrals` | [계약·검증·한계](fracture3d.md) | — |
| K 표와 하중 이력에서 Paris 법칙으로 구하는 피로 균열 진전 수명: rainflow 주기, 문턱, 파괴 인성, Walker 보정 | `galerkin.crack_growth.crack_growth_life` | [계약·검증·한계](crack_growth.md) | — |
| 3D 랜덤 기저 진동 | `galerkin.random_vibration3d.solve_random_vibration_3d` | [사용법과 검증](random_vibration3d.md) | [가진기 위의 보](../../../../../../examples/galerkin/cantilever_random_vibration_3d.py) |
| 3D 응답 스펙트럼 해석(지진·충격 설계 스펙트럼): 모드 최대 변위·응력·지점 반력·밑면 전단을 SRSS 또는 CQC(Der Kiureghian 상관)로 조합, 유효 질량 비율과 잡은 질량, 누락 질량 보정 선택 | `galerkin.response_spectrum3d.solve_response_spectrum_3d`, `DesignSpectrum`, `cqc_correlation`, `combine_modal_responses` | [계약, 검증, 한계](response_spectrum3d.md) | — |
| 3D 과도 구조동역학 | `galerkin.structural_transient3d.solve_structural_transient_3d` | [시간 이력과 에너지 수지](structural_transient3d.md) | [외팔보 펄스 및 자유 진동](../../../../../../examples/galerkin/structural_transient_3d.py) |
| 탄성의 전역 Cartesian 경계 표면하중 | `galerkin.elasticity.solve_elasticity` | [계약](elasticity_traction.md), [검증](elasticity_traction_independent_validation.md) | [elasticity_traction.py](../../../../../../examples/galerkin/elasticity_traction.py) |
| 2D 위상 최적화: SIMP, 물리 반지름 밀도 필터, 최적성 기준 갱신으로 평면 고체의 최소 순응도 | `galerkin.topology_optimization.optimize_compliance`, `evaluate_compliance` | [계약, 검증, 한계](topology_optimization.md) | — |
| 3D 위상 최적화: SIMP, 물리 반지름 밀도 필터, 최적성 기준 갱신으로 P1 사면체 고체의 최소 순응도 | `galerkin.topology_optimization3d.optimize_compliance_3d`, `evaluate_compliance_3d` | [계약, 검증, 한계](topology_optimization3d.md) | — |
| 2D·3D 주기 단위 셀: 맞은편 변·면을 묶어 얻는 유효 전도도 텐서와 강성, 3D에서는 열팽창까지(균질화), 4분의 1·8분의 1 셀 반사 도우미 | `galerkin.homogenization.homogenize_conductivity`, `homogenize_elasticity`, `homogenize_thermal_expansion` | [계약, 검증, 한계](homogenization.md) | — |
| 같은 메시의 처방 절점 Kelvin 장 아래 기계해석 | `galerkin.thermoelasticity.solve_thermoelasticity` | [계약](prescribed_temperature_thermoelasticity.md), [검증](prescribed_temperature_thermoelasticity_independent_validation.md) | [prescribed_temperature_thermoelasticity.py](../../../../../../examples/galerkin/prescribed_temperature_thermoelasticity.py) |
| 같은 메시의 절점 온도를 사용하는 3D 열탄성 | `galerkin.thermoelasticity3d.solve_thermoelasticity_3d` | [계약과 검증](thermoelasticity3d.md) | — |
| 직교 이방·일반 이방 고체의 3D 탄성과 열탄성(영역별·사면체별 강성과 팽창, 재료 축 회전) | 위 3D 풀이의 `elasticity_tensor`, `galerkin.anisotropic_material` | [규약, 거부, 검증과 한계](anisotropic_elasticity3d.md) | — |
| 3D 수분 확산(Fick, 재료 사이 습도 연속, 불투과 영역)과 흡습 팽윤 응력, 온도 변화 포함 가능 | `galerkin.moisture3d.solve_transient_moisture_3d`, `solve_steady_moisture_3d`, `solve_hygrothermal_elasticity_3d` | [모델, 한계와 검증](moisture3d.md) | — |
| 기계적 또는 열적 초기 응력 아래 3D 고체의 선형 좌굴 | `galerkin.buckling3d.solve_linear_buckling_3d` | [계약, 검증, 한계](buckling3d.md) | — |
| 평면 P1 탄성체끼리(비일치 메시) 또는 탄성체와 강체 꺾은선의 소변형 접촉, 마찰 없음 또는 하중 단계에 걸친 Coulomb 마찰, 대미끄러짐(현재 형상에서 짝짓기, 마찰 없음 또는 Coulomb 마찰): mortar 승수, 능동 집합 / 반평활 Newton | `galerkin.contact2d.solve_frictionless_contact_2d`, `solve_frictional_contact_2d`, `solve_large_sliding_contact_2d`, `solve_large_sliding_frictional_contact_2d` | [계약, 검증, 한계](contact2d.md) | — |
| 평면 P1 계면의 준정적 박리: 두께 0 응집 요소, 비가역 손상의 쌍선형 혼합 모드 법칙, 하중점 또는 간접 변위 제어와 소산 제어 대체 경로 | `galerkin.cohesive_zone2d.solve_cohesive_zone_2d`, `split_mesh_at_interface` | [계약, 검증, 한계](cohesive_zone2d.md) | — |
| 균열 경로를 미리 정하지 않는 평면 P1 물체의 준정적 취성 파괴: 상장(AT1, AT2) 손상, 체적–편차 또는 스펙트럼 인장–압축 분리, 경계 제약 비가역, 하중 계수를 따른 교대 최소화, 에너지 출력 | `galerkin.phase_field_fracture2d.solve_phase_field_fracture_2d` | [계약, 검증, 한계](phase_field_fracture2d.md) | — |
| 균열 경로를 미리 정하지 않는 3D P1 사면체 물체의 준정적 취성 파괴: 평면 상장 방법의 3D판(AT1, AT2; 체적–편차 또는 3×3 스펙트럼 분리), SuperLU 또는 AMG-CG 변위 풀이; 한 스레드에서 현실적인 크기는 약 5만 사면체 | `galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d` | [계약, 검증, 한계](phase_field_fracture3d.md) | — |
| 평면 변형 평면 P1 물체의 준정적 취성–연성 파괴: 취성 엔진의 상장 손상과 선형 등방 경화 J2 소성의 변분 결합(소성 소산도 손상으로 저감), 비가역 손상과 소성 변형률 | `galerkin.phase_field_ductile2d.solve_phase_field_ductile_2d` | [계약, 검증, 한계](phase_field_ductile2d.md) | — |
| 10절점 사면체로 된 3D 물체가 맞닿은 계면을 따라 준정적으로 박리: 같은 혼합 모드 법칙과 하중 제어 | `galerkin.cohesive_zone3d.solve_cohesive_zone_3d` | [계약, 검증, 한계](cohesive_zone3d.md) | — |
| P1 사면체 탄성체끼리(비일치 메시) 또는 탄성체와 강체 삼각형 면의 소변형 접촉, 마찰 없음 또는 하중 단계에 걸친 Coulomb 마찰, 대미끄러짐(현재 형상에서 짝짓기, 정확한 선형화, 마찰 없음 또는 Coulomb 마찰): mortar 승수, 능동 집합 / 반평활 Newton, 직접 또는 AMG 풀이 | `galerkin.contact3d.solve_frictionless_contact_3d`, `solve_frictional_contact_3d`, `solve_large_sliding_contact_3d`, `solve_large_sliding_frictional_contact_3d` | [계약, 검증, 한계](contact3d.md) | — |
| 접촉면이 절점까지 맞물린 P1 사면체 물체의 마찰 없는 소변형 접촉, 지지와 접촉이 함께 물체를 잡음: 풀기 전후의 잡힘 검사, 꼭짓점 압력, 모든 능동 집합에 분해 하나 | `galerkin.matched_contact3d.solve_matched_contact_3d` | [계약, 검증, 한계](matched_contact3d.md) | — |
| 중립면 삼각형 메시 위 전단 잠김 없는 Reissner–Mindlin 판 굽힘: clamped, hard·soft 단순지지, 압력과 집중하중 | `galerkin.mindlin_plate.solve_mindlin_plate` | [계약, 검증, 한계](mindlin_plate.md) | — |
| 적층 판(임의 각도의 등방·직교 이방 층, 신장–굽힘 결합): 압력·집중하중·온도 변화, 면내 지지 | `galerkin.laminated_plate.solve_laminated_plate`, `laminate_stiffness` | [계약, 검증, 한계](laminated_plate.md) | — |
| 복합재 적층판의 파손: 층 응력, 파손 기준 다섯과 여유 계수, 첫 층부터 마지막 층까지의 강성 저감 | `galerkin.laminate_failure.ply_failure`, `progressive_failure`, `solve_progressive_shell`, `recover_ply_stresses` | [계약, 검증, 한계](laminate_failure.md) | — |
| 파손 모드마다 파괴 에너지를 쓰는 적층 쉘·판의 손상(균열 띠): 최종 하중과 그 뒤까지의 연화, 요소가 충분히 작으면 크기와 무관 | `galerkin.laminate_crack_band.solve_crack_band_shell`, `PlyFractureEnergy` | [계약, 검증, 한계](laminate_crack_band.md) | — |
| 공간 쉘(곡면 위 평면 facet Reissner–Mindlin 삼각형: 원통, 구, 지붕), 등방 또는 적층: 압력·견인력·집중하중·온도 변화 | `galerkin.shell.solve_shell`, `solve_laminated_shell`, `planar_shell_mesh`, `galerkin.mesh.parametric_shell_mesh` | [계약, 검증, 한계](shell.md) | — |
| 판, 적층판, 쉘의 고유진동수와 모드 형상 | `galerkin.plate_shell_modes.solve_plate_modes`, `solve_laminated_plate_modes`, `solve_shell_modes`, `solve_laminated_shell_modes` | [계약, 검증, 한계](plate_shell_modes.md) | — |
| 막력 또는(쉘) 하중 아래 판, 적층판, 쉘의 선형 좌굴(완전한 모양, 방향이 고정된 하중) | `galerkin.plate_shell_buckling.solve_plate_buckling`, `solve_laminated_plate_buckling`, `solve_shell_buckling`, `solve_laminated_shell_buckling` | [계약, 검증, 한계](plate_shell_buckling.md) | — |
| 큰 변위와 큰 회전의 쉘: 한계점과 좌굴을 지나는 하중 경로, 모든 상태의 안정성(탄성, 작은 변형률) | `galerkin.shell_path.solve_laminated_shell_path`, `imperfect_mesh` | [계약, 검증, 한계](shell_path.md) | — |
| 직선 Timoshenko 보와 트러스 부재로 된 3D 골조: 단면(직사각형, 원, 관, I, 일반), 끝단 해제, 절점·선 하중, 온도; 정해석, 고유진동수, 선형 좌굴, 단면력과 섬유 응력 | `galerkin.frame3d.solve_frame_3d`, `solve_frame_modes_3d`, `solve_frame_buckling_3d`, `Member`, 단면 생성자 | [계약, 검증, 한계](frame3d.md) | — |
| 압축성 Neo-Hookean, Mooney–Rivlin, Ogden 고체의 3D 대변형 정적 해석(전체 Lagrange, P1과 곧은 변 P2 사면체, 사하중, 선 탐색과 하중 단계를 쓰는 Newton) | `galerkin.hyperelasticity3d.solve_neo_hookean_3d`, `solve_hyperelastic_3d` | [계약, 검증, 한계](hyperelasticity3d.md) | — |
| 초탄성 고체의 3D 양해법 유한 변형 동역학(전체 Lagrange P1 사면체, 집중 질량, 요소별 안정 간격의 중앙 차분, 되돌리기, 에너지와 운동량 기록; 강체 평면과 구에 대한 벌칙 접촉, Coulomb 마찰) | `galerkin.explicit_dynamics3d.solve_explicit_dynamics_3d` | [계약, 검증, 한계](explicit_dynamics3d.md) | — |
| 하중 경로를 따르는 3D 고체의 소변형 J2(von Mises) 소성(선형 등방·운동 경화, 제하·역하중, P1과 곧은 변 P2 사면체) | `galerkin.plasticity3d.solve_j2_plasticity_3d` | [계약, 검증, 한계](plasticity3d.md) | — |
| 3D 고체의 대변형 J2(von Mises) 소성(F = Fe Fp, 로그 탄성 변형률, 선형 등방 경화, 10절점 사면체의 평균 팽창) | `galerkin.finite_strain_plasticity3d.solve_finite_strain_j2_plasticity_3d` | [계약, 검증, 한계](finite_strain_plasticity3d.md) | — |
| 3D Chaboche 반복 소성: 여러 Armstrong–Frederick 배응력, 포화하는 등방 경화·연화, 라체팅(소변형) | `galerkin.chaboche_plasticity3d.solve_chaboche_plasticity_3d` | [계약, 검증, 한계](chaboche_plasticity3d.md) | — |
| 흙·암석·콘크리트의 3D Drucker–Prager 소성: Mohr–Coulomb 맞춤, 별도의 팽창각, 꼭짓점 복귀(소변형) | `galerkin.drucker_prager3d.solve_drucker_prager_3d` | [계약, 검증, 한계](drucker_prager3d.md) | — |
| 2D 적응 정상 열(P1·P2, 잔차 오차 추정, Dörfler 표시, 호출자 메시 생성기로 재메시) | `galerkin.adaptive.solve_steady_heat_adaptive` | [계약, 검증, 한계](adaptive2d.md) | — |
| 2D 적응 선형 탄성(P1, 평면 응력·평면 변형, 잔차 오차 추정, Dörfler 표시, 호출자 메시 생성기로 재메시) | `galerkin.adaptive_elasticity.solve_elasticity_adaptive` | [계약, 검증, 한계](adaptive_elasticity.md) | — |
| 3D 적응 선형 탄성(P1 사면체, 잔차 오차 추정, Dörfler 표시, Kuhn 메시의 newest-vertex bisection) | `galerkin.adaptive_elasticity3d.solve_elasticity_adaptive_3d` | [계약, 검증, 한계](adaptive_elasticity3d.md) | — |
| 3D 적응 정상 열(P1 사면체, 잔차 오차 추정, Dörfler 표시, Kuhn 메시의 newest-vertex bisection) | `galerkin.adaptive3d.solve_steady_heat_adaptive_3d`, `kuhn_mesh` | [계약, 검증, 한계](adaptive3d.md) | — |
| 해의 응력으로 보는 1차 삼각형·사면체의 지나친 뻣뻣함(굽힘, 거의 비압축성) | `galerkin.stress_recovery.linear_cell_stiffness` | [추정, 검증, 한계](stress_recovery.md) | — |
| 강성이 고르지 않은 설계에서의 같은 추정, 그리고 1차 셀의 추정 오차를 뺀 유효 텐서 | `galerkin.stress_recovery.design_stiffness`, `recovered_cell_tensor`, `recovered_cell_expansion` | [설계](stress_recovery.md#강성이-고르지-않은-설계), [주기 셀](stress_recovery.md#주기-셀) | — |
| 소성 하중 경로에서 선형 사면체가 잠기는 정도 | `galerkin.plastic_locking.estimate_plastic_locking` | [방법, 검증, 한계](plastic_locking.md) | — |
| 하중 계수가 적어서 소성 풀이가 틀리는 정도 | `galerkin.plastic_steps.estimate_load_step_error` | [방법, 검증, 한계](plastic_steps.md) | — |
| 큰 변형 이론이 선형 해의 처짐을 바꾸는 정도(늘어남, 아치, 뒤집힘) | `galerkin.large_deflection.estimate_large_deflection` | [방법, 검증, 한계](large_deflection.md) | — |
| 과도 3D 열전도를 입력과 출력에 이름이 있는 작은 상태 공간 모델로 | `galerkin.state_space3d.reduce_heat_3d` | [사용법, 검증, 한계](state_space3d.md) | — |
| 영역별 전도도 스윕을 위한 축소 기저 정상 열(평면·3D P1, greedy 또는 POD, 엄밀한 오차 한계) | `galerkin.reduced_basis.AffineSteadyHeat`, `reduce_steady_heat` | [계약, 검증, 한계](reduced_basis.md) | — |
| 절점 온도 이력으로 계산하는 3D 준정적 열탄성, 완전 접합 및 접합 부분면의 힘과 모멘트 | `galerkin.transient_thermoelasticity3d.solve_thermoelasticity_history_3d` | [입력과 시각 선택](transient_thermoelasticity3d.md) | [히터 펄스, 휨 및 접합력](../../../../../../examples/galerkin/bonded_heater_3d.py) |
| 처방 온도장 기계단계의 전체 표면하중 | `galerkin.thermoelasticity.solve_thermoelasticity` | [계약](thermoelastic_traction.md), [검증](thermoelastic_traction_independent_validation.md) | [thermoelastic_traction.py](../../../../../../examples/galerkin/thermoelastic_traction.py) |
| 정상 열전도 후 같은 메시의 기계해석(단방향) | `galerkin.thermal_mechanical.solve_steady_thermoelasticity` | [계약](thermal_mechanical_workflow.md), [검증](thermal_mechanical_independent_validation.md) | [thermal_mechanical_workflow.py](../../../../../../examples/galerkin/thermal_mechanical_workflow.py) |
| 기체 간극을 사이에 둔 강체 벽과 열·기계를 양방향으로 연성한 정상 해석(고정점) | `galerkin.thermal_mechanical.solve_gap_coupled_thermoelasticity` | [계약과 검증](thermal_mechanical_workflow.md#양방향-간극-연성) | — |
| 저장된 과도 열전도 시간 중 고른 시간의 준정적 기계해석(단방향) | `galerkin.transient_thermal_mechanical.solve_transient_thermoelasticity` | [계약](transient_thermal_mechanical.md) | [transient_thermal_mechanical.py](../../../../../../examples/galerkin/transient_thermal_mechanical.py) |
| 한 메시의 절점·요소 field, 같은 메시 전달과 물리 사이 한 방향 체인(커널 인터페이스) | `galerkin.coupling.Field`, `transfer`, `OneWayChain` | [계약](coupling.md) | — |
| 정상·과도 열전도, 탄성, 열탄성, 두 열→역학 workflow의 이름 있는 메시 영역별 구간 상수 재료 | 스칼라 k, c, Q, E, nu, alpha 대신 `{영역 이름: 값}` | [계약과 검증](multimaterial.md) | — |
| 분야별 공개 문제, 문제마다 스크립트 하나 | 공개 풀이 함수; 스크립트 `examples/galerkin/verification_*.py` | [검증 문제 모음](verification_collection.md) | [verification_common.py](../../../../../../examples/galerkin/verification_common.py)가 목록을 출력합니다 |
| 공개 기준값 벤치마크: Timoshenko (1925) 바이메탈 띠와 NAFEMS T4 | 기존 열·기계 단계; 정답 `refsol.bimetal`, `refsol.thermal_convection` | [검증](public_benchmarks.md) | [public_benchmarks.py](../../../../../../examples/galerkin/public_benchmarks.py) |
| 공개 값: NAFEMS LE1·LE10, Schäfer–Turek 2D-1, 측정한 Si/Cu 띠 휨(Calabretta 외 2021) | 기존 P2 평면 탄성, 10절점 3D 탄성·열탄성, Taylor–Hood Navier–Stokes; 사례 `tests/galerkin/published_benchmark_cases.py` | [검증](public_benchmarks.md#공개-값-nafems-le1-nafems-le10-schäferturek-2d-1-측정-휨) | — |

재료 비선형의 비공개 첫 단계로, 물질점의 Garofalo 크리프와 그 일관 접선은
[크리프](creep.md)에 정리했습니다. 아직 이를 쓰는 공개 해법은 없습니다.
비공개 3D 선형 점탄성(Prony 급수, WLF·Arrhenius 시간–온도 이동)은 [점탄성](viscoelastic.md)에
정리했습니다. 아직 이를 쓰는 공개 해법은 없습니다.

단위는 각 계약을 따릅니다. 열전도와 기계해석은 SI 미터·초·Kelvin을 쓰며, 깊이당 열량은 W/m,
깊이당 기계 하중은 N/m, 깊이당 물리 탄성에너지는 J/m입니다. 벡터 모드는 축퇴 고유공간 방향을
포함한 복소 횡·종방향 계수를 보존합니다. 장을 실수로 바꾸기 전에 고유공간 신뢰성 계약을
읽으세요.

[simcase](../simcase/overview.md)
패키지는 이 중 대부분을 JSON 문서로 실행합니다. Python 전용인 것은 [기능 표](../../capabilities.md)에 있습니다.

## 한계

- 열전도→기계 연성은 명시적 단방향 호출입니다. 변형을 열로 되먹이는 [간극 연성](thermal_mechanical_workflow.md#양방향-간극-연성)만 예외입니다. 정상 workflow는
  Dirichlet·단열 열전도만 받으며 별도 열유속/Robin이나 표면하중 확장을 받지 않습니다.
- 과도 열전도에 restart와 자동 연성은 없습니다. 선형 API는 유한한 음의
  Kelvin을 clamp하지 않습니다.
- 2D에서 열·탄성 재료는 등방성이며 이름 있는 메시 영역마다 상수입니다([multimaterial](multimaterial.md)).
  열전도율만 [온도를 따를 수 있습니다](thermal_nonlinear_conductivity.md). 3D의 열과 탄성은
  [이방성 텐서](anisotropic_elasticity3d.md)도 받습니다. 별도
  [Joule workflow](temperature_joule_heating.md)는 유효 범위가 있는 온도 의존 등방성 전기전도도를
  지원합니다. 기계해석은 선형 미소변형입니다. 표면하중 API는 전역
  Cartesian 하중을 받으며 scalar pressure 전용·로컬 프레임·follower 하중 API는 없습니다.
- `solve_cavity_box`는 진공 직육면체 PEC 상자를 다루고, `solve_material_cavity_box`는
  직육면체 손실 영역과 유한 전도도 벽을 더합니다. `solve_cavity`와 `solve_material_cavity`는
  외부 사면체 메시([형식](mesh3d_format.md))를 받되 미분 경로가 없습니다. 목표 근처 탐색
  한계는 각 계약을 읽으세요.
- 3D 희소 직접 분해는 네 코어에서 약 25k개 변 자유도까지 무리가 없습니다. 더 큰 문제에는
  반복 솔버가 필요합니다.
- 작업 스레드(`OPENPHYSICS_GALERKIN_THREADS`, 기본 1개)는 큰 3D P1 조립, 3D 열·탄성 풀이의 공액 기울기 곱, 패널 모서리
  풀이에만 쓰이며, 결과는 비트 단위로 같습니다([작업 스레드](threads.md)).

## 구성

```
src/galerkin/
  mesh.py         # Mesh data structure (boundary nodes + edges) + structured mesh generators
  assembly.py     # Stiffness K (scalar/tensor coefficients), mass M, boundary B, load vector
  solver.py       # Dirichlet reduction + scipy sparse direct solve (real/complex)
  kernels.py      # Internal: re-exports the assembly kernels, the Dirichlet solve, the physics helpers and the em kernels (consistent units)
  postprocess.py  # E = -grad V, L2 error (complex-aware)
  pml.py          # Cylindrical PML coefficients (Collino-Monk complex stretching)
  edge.py         # Lowest-order Nédélec (Whitney) edge elements: curl-curl, mass, edge-nodal coupling
  waveguide.py    # Public modes in SI and exp(-i omega t): solve_waveguide_modes, WaveguideModes, ModalPML, Bend, mode power and overlaps, degenerate_branch_derivatives
  _waveguide_kernels.py # Mixed edge/nodal vector mode solver, A x = -beta^2 B x (package-private; galerkin.kernels re-exports it)
  mode_overlap.py # Mode power, overlaps, normalisation, coupling efficiency, confinement (vector and scalar)
  stress_optic.py # Stress-optic (photoelastic) permittivity tensor and modes of a strained cross-section
  response_spectrum3d.py # Design spectra, SRSS and CQC combination, and the 3D response spectrum solve
  core_loss.py    # Magnetic core loss of computed fields (Steinmetz, iGSE, Bertotti), post-processing
  substructuring3d.py # Craig-Bampton reduction of 3D parts and the modes of their assembly
  structural_connections3d.py # Bolt preload, rigid and distributing links, point springs of 3D solids
  fatigue.py      # Rainflow counting and Miner damage (Basquin, Coffin-Manson, mean stress corrections) of load histories
  fracture3d.py   # J, K_I, K_II, K_III along a planar 3D crack front (domain and interaction integrals)
  crack_growth.py # Paris-law crack growth life from a K table and a load history
  mesh3d.py       # Mesh3D (tagged outward faces, region checks) + box_mesh (Kuhn subdivision, six tets per cube)
  assembly3d.py   # P1 tetrahedron stiffness (scalar/tensor) and mass, closed form
  edge3d.py       # Whitney edge elements on tetrahedra, all matrices closed form
  cavity.py       # Public vacuum PEC cavity in SI, box or external mesh: CavityResult, projected gradient kernel
  material_cavity.py # Public cavity with lossy materials and impedance walls in SI and exp(-i omega t): complex resonances and Q
  _cavity_common.py  # Box mesh, impedance-wall mass and numerical limits the cavity solvers share (package-private)
  mode_coordinates.py # Cartesian modal PML and constant-radius bend coordinates
  thermal.py      # Steady heat: Dirichlet, insulation, prescribed flux, Robin
  hexahedra.py    # 8절점·27절점 육면체 메시와 그 위의 정상 열·선형 탄성·열응력·고유진동수
  thermal3d.py    # Steady heat on tetrahedral meshes: P1, Dirichlet faces, insulation
  electric.py     # Steady electric conduction
  electrostatics.py # Electrostatics with node-set conductors and the capacitance matrix
  magnetostatics.py # 2D magnetostatics (A_z, A_phi) and the inductance matrix
  _magnetostatics_common.py # Permeability, conductor and flux-wall inputs and the P1/P2 space shared with eddy_current (package-private)
  _applied_field.py # Uniform applied magnetic field of eddy_current and eddy_current_axisymmetric (package-private)
  _p2_geometry.py # 2D P2 풀이들이 함께 쓰는 P2 공간과 직선·곡선(등매개) 삼각형 기하 (패키지 비공개)
  _p2_boundary.py # 2차 변을 따르는 P2 변 규칙과 P2 열·탄성 풀이의 필수 자료(절점·태그 키) (패키지 비공개)
  _heat_p2.py     # solve_steady_heat의 element_order=2 본체 (패키지 비공개)
  _elasticity_p2.py # solve_elasticity의 element_order=2 본체 (패키지 비공개)
  weak_form.py    # 약형식으로 쓰는 사용자 정의 선형 PDE: Lagrange P1/P2 공간, 항, 조립과 풀이
  _lagrange.py    # weak_form 아래의 Lagrange P1/P2 기저, 구적 규칙, 자유도 표와 경계 면 조각 (패키지 비공개)
  _bh_laws.py       # The nonlinear B-H laws behind FrohlichBH and BHCurve, read by the 2D and 3D solves (package-private)
  stokes.py         # 2D steady Stokes flow (Taylor–Hood P2–P1)
  _stokes_common.py # The Taylor–Hood system (planar and axisymmetric), input checks and boundary flow and shear summaries behind stokes and navier_stokes (package-private)
  _flow_coordinates.py # The coordinate_system argument (cartesian or axisymmetric) of stokes and navier_stokes (package-private)
  navier_stokes.py  # 2D steady Navier–Stokes flow (Taylor–Hood, Picard then Newton)
  _navier_stokes_common.py # The Navier–Stokes system (mass density, convection and its Newton part, residual) on the Taylor–Hood system (package-private)
  transient_navier_stokes.py # 2D transient Navier–Stokes flow (BDF2, Newton per step)
  level_set.py # 2D level sets, redistancing and two-phase flow with surface tension
  electrochemistry.py # 2D current distributions: Nernst–Planck with electroneutrality, Butler–Volmer
  lithium_ion.py # lithium-ion cell, P2D (Doyle-Fuller-Newman), constant-current discharge
  semiconductor.py # 2D steady drift-diffusion (box method, Scharfetter-Gummel)
  _drift_diffusion.py # its box geometry, residuals, Newton and Gummel
  species_transport.py # 2D transport of diluted species with mass-action reactions (Newton, TR-BDF2, SUPG)
  species_transport3d.py # 3D transport of diluted species with mass-action reactions (direct or GMRES-ILU)
  _species_core.py # the dimension-free species core shared by the 2D and 3D engines (package-private)
  _p1_transport.py # P1 triangle geometry, midpoint and edge rules, streamline length and SUPG tau behind species_transport (package-private)
  compressible_flow.py # 2D compressible inviscid flow (Euler equations, cell-centred finite volumes, HLLC)
  conjugate_heat.py # 2D steady conjugate heat transfer (advection–diffusion through solid and fluid, SUPG)
  property_laws.py # temperature laws of a material property (Sutherland, a general callback, a temperature table)
  transient_conjugate_heat.py # 2D transient conjugate heat transfer (TR-BDF2 or backward Euler, SUPG, a flow that may vary in time)
  porous_flow.py # 2D steady and transient Darcy flow (P1, P2)
  thin_film.py  # Thin-film flow by the Reynolds equation: liquid with cavitation, gas with slip, squeeze film
  elastohydrodynamic.py  # Elastohydrodynamic lubrication: the line and the point contact of two elastic bodies
  poroelasticity.py # 2D quasi-static Biot poroelasticity, plane strain (Taylor–Hood)
  participating_radiation.py # 2D radiation in absorbing, emitting and scattering media (P1, discrete ordinates), alone or with conduction
  _participating_inputs.py # its directions and input checks (package-private)
  _participating_transfer.py # its P1 and discontinuous transport operators, GMRES and preconditioner (package-private)
  _porous_common.py # Spaces, assembly, boundary data and the equilibrated, refined solve behind porous_flow and poroelasticity (package-private)
  _stokes3d_common.py # The 3D Taylor–Hood Stokes system (quadrature, viscous and divergence matrices, loads, prescribed velocities, input checks, flow and shear summaries) behind stokes3d (package-private)
  navier_stokes3d.py # 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra, Picard then Newton)
  _navier_stokes3d_common.py # The 3D Navier–Stokes system (convection and its Newton part, linear solves, residual, mass density) on the 3D Taylor–Hood system (package-private)
  transient_navier_stokes3d.py # 3D transient Navier–Stokes flow (Taylor–Hood tetrahedra, BDF2, Newton per step)
  mhd_duct.py # fully developed liquid-metal duct flow in a magnetic field (P2 velocity and potential), graded mesh
  _mhd_duct_common.py # its boundary conditions and element integrals (package-private)
  duct_heat.py # 액체금속 관로의 완전 발달 온도(P2), Nusselt 수
  duct_buoyancy.py # 가열되는 수직 액체금속 관로의 완전 발달 유동과 온도, 임계 가열
  _buoyant_flow_field.py # buoyant_flow의 액체에 걸리는 자기력(패키지 내부용)
  _mhd_heat.py # 액체금속 결과의 적분점 줄·점성 발열(패키지 내부용)
  _mhd_layers.py # cells through the Hartmann and side layers, and the warning for too few (package-private)
  mhd.py # steady 2D liquid-metal flow with its current in a given magnetic field
  mhd3d.py # the same in 3D on tetrahedra
  _mhd_common.py # their electric part (BDM1 current, potential trace) and the coupled Newton solve (package-private)
  particle_tracing.py # Charged and drag particles through given 3D fields, with walls
  ray_tracing.py      # Rays through 3D regions of given refractive index: refraction, total reflection, graded index
  _mesh_walk.py       # Straight segments through a tetrahedral mesh, face by face, to their first wall (package-private)
  conjugate_heat3d.py # 3D steady conjugate heat transfer (advection–diffusion through solid and fluid, SUPG)
  piezoelectric.py  # 2D plane-strain linear static piezoelectricity (P1, P2)
  piezoelectric3d.py  # 3D linear static piezoelectricity (P1, P2 tetrahedra)
  eddy_current.py   # 2D time-harmonic eddy currents and the series impedance matrix
  magnetostatics3d.py # 3D magnetostatics on Nedelec tetrahedra, tree-cotree gauge, inductance (internal)
  eddy_current3d.py # 3D eddy currents (A*-V) on Nedelec tetrahedra and the impedance matrix (internal)
  _magnetostatics3d_common.py # Whitney integrals and curls, flux walls, tree-cotree gauge, permeability and current load shared by magnetostatics3d and eddy_current3d (package-private)
  eddy_current_axisymmetric.py # axisymmetric eddy currents and coil impedance
  transient_eddy_current.py # 2D transient (time-domain) eddy currents, planar and axisymmetric
  circuit_eddy_current.py # lumped circuits (R, L, C, sources) coupled to 2D transient eddy currents
  rotating_machine.py # 2D rotating machines: sliding circle, magnets, windings, torque
  circuit_rotating_machine.py # lumped circuits coupled to a 2D rotating machine
  circuit_eddy_current3d.py # lumped circuits coupled to 3D transient eddy currents (internal)
  induction_heating.py       # axisymmetric eddy-current loss -> steady heat, one way
  electrostatics3d.py # 3D electrostatics on tetrahedra and the capacitance matrix in F
  _electrostatics_common.py # Conductor, gauge and permittivity inputs the 2D and 3D electrostatics share (package-private)
  materials.py    # Scalar or {region name: value} material lookup
  heat_source.py  # Elementwise volumetric heat sources bound to one mesh
  joule_heating.py, temperature_joule_heating.py # Electric -> heat, constant and temperature-dependent
  transient_heat.py               # Transient heat, backward Euler
  _heat_kernels.py                # Boundary system, 3D source load and face map the heat solvers share (package-private)
  _public.py                      # Text refusal, inward-to-outward data and result surfaces of the public galerkin APIs (package-private)
  _conventions.py                 # to_kernel/to_public: the one place a complex value changes time convention (package-private)
  elasticity.py                   # Static plane stress/strain elasticity and traction
  thermoelasticity.py             # Mechanics under a prescribed temperature field
  thermal_mechanical.py           # Steady heat -> mechanics workflow
  transient_thermal_mechanical.py # Stored transient heat -> quasistatic mechanics
  _thermal_mechanical_common.py   # Input isolation the two heat-to-mechanics workflows share (package-private)
  _gap_coupling.py                # Gap edges, local gap and gap heat of the two-way gap coupling (package-private)
  _mechanics_kernels.py           # Elasticity/thermoelasticity helpers and the temperature-snapshot hashes (package-private)
  _moving.py                      # The moving-mesh solves behind motion= (package-private)
  core/           # Shared layer: checks, edge numbering and signs, element kernels, assembly, sparse solve and eigen adjoints, array backends
  coupling/       # Fields on one mesh, same-mesh transfer, one-way chains
  gmsh.py         # Read/write Gmsh .msh (ASCII 2.2 and 4.1) — Gmsh never linked
  round_surfaces.py  # Warn of volume that a mesh file's flat faces cut off a round shape
  interop.py      # from_mesher: adapt a mesh built elsewhere (meshine, gmshio, ...)
```

모듈은 층으로 놓입니다. 물리 모듈 아래 coupling과 공개 조립 모듈, 그 둘 아래 core,
core 아래 메시 형식이 있습니다.
[아키텍처](../../architecture.md#galerkin-안-core-physics-coupling)에 층 설명과
[새 물리 추가하기](../../architecture.md#새-물리-추가하기) 절차가 있습니다.

공개 조립 함수(`assemble_stiffness`, `assemble_mass`, `assemble_boundary_mass`,
`assemble_curlcurl`, `assemble_edge_mass`, `assemble_edge_grad`, 그 `_3d` 판과
`assemble_mode_system`)는 SciPy sparse 행렬이 아니라 sparse 배열(`csr_array`)을
돌려줍니다. `@`가 행렬곱, `*`가 원소별 곱이고 `sum(axis=...)`는 1차원 배열을
돌려줍니다. 색인 배열은 예전 `csr_matrix`처럼 들어맞는 한 32비트이므로, 지원하는
모든 SciPy에서 `scipy.sparse.csgraph`에 바로 넘길 수 있습니다.

해석해·수렴·독립 검증 시험, 예제, 문서는 패키지 밖, 저장소 루트의 `tests/galerkin/`,
`examples/galerkin/`, `docs/packages/galerkin/`(한국어는
`docs/locales/ko/pages/packages/galerkin/`)에 있습니다.

`galerkin.from_mesher`는 `nodes`, `triangles` 또는 `tetrahedra`, `regions`, `region_names`와
경계 변·면을 제공하는 객체를 변환하고, `Mesh.by_region({"core": ..., "clad": ...})`은 영역
이름을 요소별 재료 배열로 바꿉니다. meshine과 gmshio로 확인했으며 둘 다 엔진의 의존성이
아닙니다. 3D 형식과 규칙, 벽 이름 체계는 [사면체 메시 형식](mesh3d_format.md)에 있습니다.
2D `Mesh`는 3D 메시처럼 영역 이름을 한 번씩만 가지며, 되풀이된 이름은 거부합니다. 이름이 같은 부분들은 한 영역이므로 그 삼각형들에
`regions`의 같은 번호를 주십시오. `layered_rectangle_mesh`, `layered_annulus_mesh`, `disk_mesh`는 같은 이름을 받은 층을 스스로 한 영역으로 묶습니다.
`by_region`은 영역 번호 순서의 목록도 받으며, 값은 영역마다 정확히 하나여야 합니다. 두 이름을 가진 세 층에는 값이 두 개입니다.
어느 영역에도 속하지 않은 삼각형에는 값이 없습니다. `read_msh`는 물리 그룹 밖 표면의 삼각형에 번호 -1을 줍니다. `by_region`과 영역별로 준
모든 풀이 입력은 그런 메시를 거부합니다. 수 하나로 준 값과 이름으로 고른 도체는 그대로 쓸 수 있습니다.

Gmsh `.msh` 파일 판독기는 역할이 다른 두 가지가 있습니다. 새 코드의 표준은 `gmshio`입니다.
MSH 4.1을 Gmsh의 전체 요소 유형으로 읽고 Gmsh 실행 파일을 직접 실행할 수 있습니다.
`galerkin.read_msh`는 이미 있는 ASCII 2.2 또는 4.1 파일을 의존성 없이 읽는 파서입니다.
평면 메시에 대해서는 `from_mesher(gmshio.to_fem2d(gmshio.read_msh(path)))`와 같은 `Mesh`를
돌려줍니다. 물리 표면이 영역과 영역 이름이 되고, 물리 곡선이 경계 변과 절점이 되며, 쓰이지
않는 절점은 버립니다. `write_msh`는 이를 2.2 형식으로 다시 쓰며, 어느 OS에서나 줄 끝은 LF입니다
(`read_msh`는 CRLF 파일도 똑같이 읽습니다). 사면체 메시는 physical
volume을 영역으로(모든 사면체가 하나에 들 때), physical surface를 `tagged_faces`로, 그 절점
집합을 `boundary`로, 메시 안쪽의 표면 그룹을 `interfaces`로(아래) 담은 `Mesh3D`를 돌려줍니다. 요소가 없는
이름 있는 물리 그룹은 Gmsh가 `.geo`의 빈 그룹(`Physical Curve("x") = {};`)으로 쓰는 것으로,
gmshio처럼 유지합니다. 빈 경계 그룹(형태 (0, 2)의 `boundary_edges` 또는 형태 (0, 3)의
`tagged_faces`, 빈 `boundary` 절점 집합)이나 셀 없는 영역 이름이 되며, 다른 그룹 사이에서 태그
순서를 따릅니다. 전에는 사라져서 두 리더가 같은 파일을 달리 읽었고, 그 그룹을 가리키는 조건은
나중에 `KeyError`로 실패했습니다. 셀 없는 영역도 영역이므로 재료 맵은 그 값도 줘야 합니다.
요소가 있는 그룹이 이미 쓰는 이름의 빈 그룹은 아무것도 더하지 않습니다. `write_msh`는 요소 없는
그룹을 여전히 쓰지 않습니다. Gmsh가 다시 저장하면 그런 그룹을 버리기 때문입니다.

물리 이름은 Gmsh 4.15.2로 잰 meshine `write_msh`, gmshio `.geo` 이름, simcase 경계 태그의
규칙을 따릅니다. `write_msh`는 파일을 열기 전에 `str`이 아닌 이름(`TypeError`)과 Gmsh에서
그대로 돌아오지 않을 이름(`ValueError`)을 거부합니다. 빈 이름, 큰따옴표·NUL·줄바꿈
(`str.splitlines`가 줄을 나누는 모든 문자)·짝 없는 서로게이트가 든 이름, UTF-8로
`galerkin.gmsh.MAX_NAME_BYTES`(128)바이트를 넘는 이름입니다. 전에는 한 그룹으로 합쳐지던
같은 영역 이름 두 개와, `int`가 아니거나 0이거나 두 이름이 함께 쓰는 `physical` 태그도
거부합니다. `read_msh`는 UTF-8로 읽고 `\n`에서 줄을 나누므로(CRLF도 같게 읽음) 이름은
`\x0b`, U+2028처럼 Gmsh가 이름 안에 보존하는 문자를 그대로 유지합니다. Gmsh가 빈 메시로
읽는 CR 줄끝만 쓴 파일은 거부합니다. UTF-8이 아닌 파일은 경로, 줄, 열, 바이트를 밝히는
`GmshFormatError`를 냅니다. 경계 차원에서 이름이 같은 물리 그룹 두 개는 전에는 마지막
것만 남았지만 이제 거부합니다. Gmsh 자체도 차원마다 이름 하나에 그룹 하나만 둡니다.
이름이 같은 물리 체적 두 개도 거부합니다. 전에는 파일을 밝히지 않고 `Mesh3D`에서
실패했지만, 이제 `GmshFormatError`가 경로와 두 태그를 밝힙니다. 평면 메시에서 이름이 같은
물리 표면 두 개도 거부합니다. 전에는 이름이 같은 영역 두 개로 읽혔지만, Gmsh가 이런 파일을 다시
저장하면 첫 그룹에만 이름이 남고 gmshio는 둘째 그룹의 삼각형을 영역 -1에 넣습니다.

음수 `physical` 태그는 그대로 둡니다. `read_msh`도, Gmsh 4.15.2가 `msh41`로 저장한 파일도 이를
되읽습니다. `msh22`로 저장하면 Gmsh는 `$PhysicalNames`에 음수 태그와 이름을 남기지만 요소마다
양수 태그를 쓰고 절점 순서를 뒤집습니다. 그래서 전에는 그룹이 번호(`"1"`)로 불리고 방향이
반대로 돌아왔습니다. 이제 `read_msh`는 경로와 두 태그를 밝히며 이런 파일을 거부합니다.
`msh41`로 저장하거나 양수 태그를 쓰세요.

`read_msh`는 gmshio와 마찬가지로 요소에서 그룹을 만들므로, `write_msh`는 돌아오지 않을 경계
이름과 영역도 파일을 열기 전에 거부합니다. `physical`을 주면 `mesh.boundary`(평면 메시는
`mesh.boundary_edges`도)의 이름을 빠짐없이, 그 밖의 이름 없이 담아야 합니다. 변이 없는 경계,
외부 면을 절점 집합이 하나도 덮지 않는 입체 경계, 셀이 없는 영역은 `ValueError`를 냅니다.
전에는 이들이 아예 쓰이지 않거나 빈 그룹으로 쓰여 읽을 때 사라졌습니다. 입체 경계는 세 절점이
모두 절점 집합에 든 외부 면을 받으며, 두 이름의 절점 집합에 함께 드는 외부 면이 있으면 두 이름과
공유 면 수를 밝히는 `ValueError`를 냅니다. 면은 그룹 하나에만 쓰이므로, 전에는 다른 이름이 아무
말 없이 작아져 돌아왔습니다(`x0`과 모든 경계 절점을 담은 `wall`이면 `wall`이 면 48개 중 40개로
돌아옴). 면을 두 이름 모두에 쓰는 것도 답이 아닙니다. `Mesh3D`는 외부 면마다 태그를 하나만 두므로
그런 파일은 `check()`에서 실패하고, Gmsh 4.15.2가 다시 저장하면 면이 중복되거나 빠집니다.

물리 그룹마다 elementary 엔티티를 따로 쓰므로, Gmsh가 읽고 다시 저장한 파일(`msh22`나
`msh41`)도 `read_msh`와 gmshio 모두에서 경계 그룹과 영역이 섞이지 않습니다. Gmsh는 어느
영역에도 속하지 않은 삼각형(영역 -1)을 저장하지 않습니다. 그래서 그렇게 다시 저장하면 그 옆의
경계 변이 어떤 삼각형도 쓰지 않는 절점을 가리키게 되고, `read_msh`는 파일을 거부합니다. 파일을
Gmsh에 넘기기 전에 모든 삼각형에 영역을 주세요.

사면체 메시에서 `write_msh`는 모든 경계 삼각형을 법선이 메시 바깥을 향하도록,
`Mesh3D.outward_boundary_faces()`의 순서로 감아 씁니다. 그래서 `read_msh`가 돌려주는 메시는
Gmsh 4.15.2가 파일을 `msh41`이나 `msh22`로 다시 저장한 뒤에도 `Mesh3D.check()`를 통과하고,
gmshio의 `to_fem3d`도 같은 바깥쪽 면을 읽습니다. 전에는 정렬한 절점 세 쌍을 썼으므로 면의 절반쯤이
안쪽을 향했고(`box_mesh(1, 1, 1, 2, 2, 2)`에서 48개 중 24개), `check()`가 다시 읽은 메시를
거부했습니다. 평면 메시에서 `write_msh`는 경계 변을 `mesh.boundary_edges`에 든 그대로 씁니다.
평면 `Mesh`에는 변 방향 규칙이 없고, 변은 `read_msh`로 읽어도, Gmsh가 다시 저장한 뒤에도 같은
방향으로 돌아옵니다.

사면체 파일에서 모든 면이 두 사면체 사이에 있는 표면 그룹(meshine
`write_msh(interfaces=True)`의 `"die|mold"` 그룹 등)은 경계가 아닙니다. `read_msh`는 이를
`from_mesher`가 gmshio의 `interior_faces`를 다루듯 양쪽 영역으로 키를 정해
`Mesh3D.interfaces[(a, b)]`에 저장합니다([사면체 메시 형식](mesh3d_format.md) 참고). 전에는
이런 그룹이 `tagged_faces`에 들어가 `check()`가 실패했고, `kernels.dirichlet_from_faces`는
메시 안쪽 절점을 고정했습니다. 한 영역 쌍 사이에 있지 않은 그룹은 `GmshFormatError`로
거부합니다. 외부 면과 내부 면이 섞인 그룹은 `tagged_faces`에 남고 `check()`가 보고합니다.
그룹 자체의 이름(`"seam"` 같은 Gmsh 이름이나 meshine의 `"die|mold"`)은 `read_msh`와
`from_mesher` 모두 `interfaces`와 같은 키로 `Mesh3D.interface_names[(a, b)]`에 남깁니다. 전에는
버렸습니다. `QuadraticMesh3D`와 공동·이동 메시 솔버는 메시를 복사할 때 이를 함께 옮깁니다.
인터페이스에 이름이 없던 메시는 `interface_names == {}`입니다.

## 메시 검증 캐시

모든 2D 솔버는 `galerkin.core.triangles.triangle_geometry`로 메시를 검사합니다(정합
매니폴드, 겹치는 삼각형·매달린 노드·힌지 없음). 검증된 결과는 `mesh.nodes`와
`mesh.triangles`의 내용(dtype·shape·바이트의 SHA-256과 방향 플래그)을 키로 캐시되므로,
한 메시는 솔버 호출·Joule 반복·문서 단계가 몇 번이든 한 번만 검사됩니다. 캐시는 최대
`GEOMETRY_CACHE_ENTRIES`(8)개의 메시를 보관하고 가장 오래 쓰지 않은 항목을 버리며, 호출자마다
자기 복사본을 돌려줍니다. 제자리에서 바뀐 메시는 새 내용이므로 다시 검증되고, 거절된 메시는
캐시되지 않습니다. `clear_geometry_cache()`로 비울 수 있습니다.

## 시험

엔진은 닫힌 형태 해와 출판된 기준해를 담은 별도 패키지
[galerkin-refsol](../galerkin-refsol/overview.md)로
채점합니다. 같은 저장소에 있지만 독립 구현이며, 기준해 패키지는 채점 대상 솔버를 import하지
않습니다. `tests/galerkin/test_independence.py`는 엔진이 기준해를 import하지 않고 의존성이 numpy와
scipy뿐임을 강제합니다.

```bash
# From the repository root
python -m pip install -e packages/galerkin   # engine only: numpy and scipy
# Install the full local test stack using the repository README.md, then:
python -m pytest -q tests/galerkin
python -m pytest -q tests/galerkin -m "not slow"
```

모든 명령은 저장소 루트에서 실행합니다. 편집 가능 설치가 `galerkin`을 경로에 넣으므로
시험과 예제는 `PYTHONPATH` 설정 없이 실행됩니다.

예제는 시험 extra 없이도 실행되도록 자체 해석해를 갖고 있으며, 두 시험이 이 독립 구현을
refsol과 대조해 둘이 어긋나지 않게 합니다. 전자기·공진기 솔버를 만들 때 기록한 측정은
[단계별 검증 결과](milestone_validation.md)에 있습니다.

## 실행

```bash
python examples/galerkin/coax_convergence.py        # electrostatics convergence
python examples/galerkin/waveguide_convergence.py   # Helmholtz convergence
python examples/galerkin/cylinder_scattering.py     # cylinder scattering
python examples/galerkin/cylinder_scattering_pml.py # ABC vs PML
python examples/galerkin/waveguide_modes.py         # waveguide cutoff eigenmodes
python examples/galerkin/fiber_modes.py             # step-index fibre vector modes
python examples/galerkin/cavity_modes.py            # 3D PEC cavity
python examples/galerkin/mesh_io.py                 # Gmsh reader
python examples/galerkin/thermal_steady2d.py        # steady heat
python examples/galerkin/electric_steady2d.py       # steady electric conduction
python examples/galerkin/joule_heating.py           # electric -> heat, one way
python examples/galerkin/temperature_joule_heating.py # temperature-dependent Joule heating
python examples/galerkin/elasticity_traction.py     # elasticity with traction
python examples/galerkin/thermoelastic_traction.py  # prescribed-temperature mechanics
python examples/galerkin/visualize.py               # figures
```

## 라이선스

Apache License 2.0 — [LICENSE](../../../../../../packages/galerkin/LICENSE), [NOTICE](../../../../../../packages/galerkin/NOTICE)를 참조하세요.

Copyright 2026 Yongha Kim (FieldAlgo)

Gmsh는 GPL-2.0-or-later의 별도 프로그램입니다. 이 엔진에 배포되거나 링크되지 않습니다.
`galerkin.gmsh`는 공개 MSH ASCII 형식의 독립 판독기이며 Gmsh 자체를 사용할 때는 별도 실행
파일로 실행합니다. 따라서 GPL은 `galerkin` 또는 이를 사용하는 코드로 확장되지 않습니다.

이 프로젝트는 Gmsh 프로젝트와 제휴하지 않으며 그 프로젝트의 보증이나 지원을 받지 않습니다.

[정상 전기전도: Python API, Joule 발열과 Neumann 기준 전위](electric_steady2d.md).

[2D 정전기와 정전용량 행렬: 절점 집합 도체, 전하와 기준](electrostatics.md).

[축대칭 정전기: (r, z) 메시, 축, F 단위 정전용량과 검증](electrostatics_axisymmetric.md).

[개방 공간의 축대칭 정전기: 정확한 Dirichlet-to-Neumann 경계](electrostatics_open_boundary.md).

[2D 정자기: 평면 A_z와 축대칭 A_phi, 인덕턴스와 검증](magnetostatics.md).

[2D Stokes 유동: Taylor–Hood, 안정성, 검증](stokes.md).

[2D 정상 Navier–Stokes 유동: 풀이, 이어 풀기, 검증](navier_stokes.md).

[Spalart–Allmaras 모델의 2D RANS: SUPG, Newton, 검증과 평판 한계](rans.md).
[Menter k-ω SST 모델의 2D RANS: 식, 경계 조건, 검증과 한계](rans_sst.md).

[2D 유체–구조 연성: St. Venant–Kirchhoff 고체, 정상과 비정상 분할 연성, Turek–Hron FSI1과 FSI3](fsi.md).
[2D 정상 자연 대류(Boussinesq): 연성 Newton, 이어 풀기, 데운 공동](buoyant_flow.md).

[2D 과도 자연 대류(Boussinesq): BDF2, 단계마다 Newton, 재시작, 8:1 공동 연구](transient_buoyant_flow.md).

[2D 저마하 기체 자연 대류: 가변 밀도, 닫힌 부분마다의 열역학적 압력, 비-Boussinesq 공동](low_mach_buoyant_flow.md).
[3D 정상 자연 대류(Boussinesq): 연성 Newton, 직접·반복 풀이, 에너지 수지, 반올림](buoyant_flow3d.md).
[3D 정상 Navier–Stokes 유동: Taylor–Hood 사면체, Newton, 검증](navier_stokes3d.md).

[3D 정상 유체–구조 연성: 초탄성 고체, 전치 경계면 전달의 분할 연성, FSI1 판재와 Richter 판](fsi3d.md).

[3D 비정상 유체–구조 연성: 움직이는 격자 유동, 동적 St. Venant–Kirchhoff 고체, 재시작이 있는 분할 연성, 마개 기둥](fsi3d_transient.md).

[3D 과도 Navier–Stokes 유동: BDF2, 단계별 Newton, 벽 힘, 검증](transient_navier_stokes3d.md).

[자기장 속 액체금속의 관로 유동: 벽, 경계층, 검증](mhd_duct.md).

[액체금속 유동의 열: 벽 온도, Nusselt 수, 검증](duct_heat.md).

[가열되는 수직 관로의 액체금속 유동: 임계 가열, 검증](duct_buoyancy.md).

[자기장 속 액체금속 유동, 2D와 3D: 연성, 전하 보존, 검증](mhd.md).

[주어진 3D 장 속 입자 추적: 전하, 항력, 벽, 검증](particle_tracing.md).

[굴절률이 주어진 3D 영역 속 광선 추적: 렌즈, 분포 굴절률, 법선, 검증](ray_tracing.md).

[3D 정상 공액 열전달: 대류–확산, SUPG, 검증](conjugate_heat3d.md).
[2D 평면 변형률 압전: 규약, 전극, 검증](piezoelectric.md).
[3D 압전: 규약, 전극, 검증](piezoelectric3d.md).

[2D 과도 Navier–Stokes 유동: BDF2, 단계별 Newton, 검증](transient_navier_stokes.md).
[움직이는 격자 위의 2D 유동(ALE)과 고체 동역학: 기하 보존, 시간 차수, CFD3과 CSM3](ale_navier_stokes.md).

[2D level set과 2상 유동: 이류, 재거리화, 표면장력, 상승 기포와 검증](level_set.md).

[2D 전기화학 전류 분포: 수송, 전극 반응, 다공성 전극, 대류, 한계 전류, Cottrell, 검증](electrochemistry.md).
[다공성 전극(P2D) 모형의 리튬 이온 전지: 정식화, 입력 검사, 단계 추정, PyBaMM 레퍼런스, 검증](lithium_ion.md).
[2D 반도체 drift–diffusion: box 방법, Scharfetter–Gummel, 접촉, 바이어스 램프, 한계와 검증](semiconductor.md).
[2D 압축성 유동: Euler 방정식, HLLC, 경계 조건, 충격파와 팽창, 검증](compressible_flow.md).

[반응이 있는 희석 화학종의 2D 수송: 반응 속도, 경계 조건, SUPG, TR-BDF2, 수지, 검증](species_transport.md).
[반응이 있는 희석 화학종의 3D 수송: 사면체, 구적, GMRES, 검증](species_transport3d.md).

[2D 정상 공액 열전달: 대류–확산, SUPG, 검증](conjugate_heat.md).

[2D 과도 공액 열전달: TR-BDF2, 시간 영역 SUPG, 수지, 검증](transient_conjugate_heat.md).

[RANS 유동 속 2D 난류 강제 대류: 난류 전도도, SUPG, 검증](turbulent_heat.md).

[2D 다르시 유동: 정상과 과도, 비등방, 중력, 검증](porous_flow.md).

[2D 변포화 유동(Richards 방정식): 토양, 침출면, 질량 수지, 검증](richards.md);
[3D 변포화 유동(Richards 방정식): 사면체, 총량, 검증](richards3d.md).
[얇은 막 유동: 공동이 있는 베어링, 미끄럼이 있는 기체 막, 압착막, 검증](thin_film.md).
[탄성유체윤활: 선접촉, 검증](elastohydrodynamic.md),
[열을 함께 푸는 선접촉, 검증](thermal_elastohydrodynamic.md),
[점접촉, 검증](elastohydrodynamic_point.md).

[2D 참여 매질의 열복사: P1, 구분종좌표, 전도 연성, 검증](participating_radiation.md).

[2D 다공 탄성(Biot): Terzaghi, Mandel, 비배수 극한, 검증](poroelasticity.md).

[2D 와전류: 단위 길이당 직렬 임피던스, 표피 효과와 검증](eddy_current.md).

[고리 전류의 축대칭 인덕턴스: H_phi, 직류와 완전 도체](axisymmetric_inductance.md).

[3D 정자기: Nédélec 사면체, 트리–코트리 게이지, 인덕턴스와 검증](magnetostatics_3d.md).

[3D 와전류: Nédélec 사면체 위 A*–V, 임피던스와 검증](eddy_current_3d.md).

[파동과 표피 깊이에 맞는 셀: 3D 음향·와전류·Maxwell 풀이의 경고](wave_cells.md).

[3D 과도 와전류: Nédélec 사면체 위 시간 영역 A*, 검증](transient_eddy_current_3d.md).

[주파수 영역 축대칭 TM0: 포트, 열린 경계, S 파라미터와 검증](axisymmetric_tm0.md).

[축대칭 와전류: 판·원통 위 코일 임피던스와 검증](eddy_current_axisymmetric.md).

[2D 과도 와전류: 평면·축대칭 시간 영역 풀이와 검증](transient_eddy_current.md).

[2D 과도 와전류와 회로의 결합: 소자, 부호, 한계와 검증](circuit_eddy_current.md).

[2D 회전기: 회전자가 도는 토크·역기전력·코깅과 검증](rotating_machine.md).

[2D 회전기와 회로의 결합: 부호, 시간 간격과 피치, 검증](circuit_rotating_machine.md).

[3D 과도 와전류와 회로의 결합: 가지, 비용, 검증](circuit_eddy_current_3d.md).

[유도 가열: 축대칭 와전류 손실 밀도를 정상 열원으로, 검증](induction_heating.md).

[3D 유도 가열: 3D 와전류 손실 밀도를 정상 열원으로, sigma(T) 반복, 검증](induction_heating_3d.md).

[2차(P2) 정전기: 미지수, 결과와 관측 차수](electrostatics_p2.md).

[2차(P2) 정상 열, 직선 변 또는 곡선 변: 범위, 지정 온도와 검증](thermal_p2.md).

[2차(P2) 평면 탄성, 직선 변 또는 곡선 변: Lamé, Kirsch와 검증](elasticity_p2.md).

[약형식으로 쓰는 사용자 정의 PDE: 공간, 항, 풀이와 검증](weak_form.md).

[3D 정전기: 사면체 위의 노드 집합 도체, F 단위 정전용량 행렬, 세분화에 따른 면 근사 구](electrostatics_3d.md).

[개방 공간의 3D 정전기: Kelvin 변환한 바깥](electrostatics_3d_open.md).

[정전기력: 가상 일, 모서리와 검증](electrostatic_force.md).

[2D 정전 구동: 풀인과 검증](electrostatic_actuation.md).

[준정전 해석: 전하 이완, 손실 유전체, 검증](electroquasistatic.md).

[3D 정전 구동: 풀인, 초기응력, 고유진동수와 검증](electrostatic_actuation3d.md).
