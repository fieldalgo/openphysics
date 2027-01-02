# simcase — 모델 문서와 헤드리스 실행기

[English](../../../../../packages/simcase/overview.md) | **한국어**

[전체 문서 색인](https://github.com/fieldalgo/openphysics/blob/main/docs/locales/ko/pages/index.md)

`simcase`는 JSON 모델 문서와 이를 실행하는 엔진을 정의합니다. 문서는 형상·재료·물리·메시 설정·study를 담고, 한 명령이 meshine(메시), physmat(재료), galerkin(FEM)을 거쳐 결과를 기록합니다. 문서를 편집하는 브라우저 UI는 같은 설치의 [선택적 하위 패키지](#브라우저-ui)이며 엔진은 이에 의존하지 않습니다.

```bash
# From the repository root; installs the local runtime packages together.
python -m pip install -e packages/meshine -e packages/physmat -e packages/galerkin -e packages/simcase
python -m simcase example soi_strip -o model.json
python -m simcase validate model.json
python -m simcase run model.json                          # -> model_results/
python -m simcase geometry model.json                     # 버전 1 형상 블록의 영역 복합체
python -m simcase derive model_results requests.json      # 저장된 결과의 파생값
python -m simcase evidence model_results                  # 결과를 어디까지 믿어도 되는지(../../results/evidence.md)
python -m simcase state-space model_results --format fmu   # 저장된 상태 공간 모델을 npz, mat, fmu로
python -m simcase material cell_results                   # 3D 셀을 재료로(homogenization.md)
python -m simcase optimize spec.json                      # 설계 최적화(optimization.md)
python -m simcase uncertainty spec.json -o uq             # 불확도와 민감도(uncertainty.md)
```

패키지와 CLI의 이름은 `simcase`입니다. JSON 버전 필드는 `"openphysics": "0.3"`이며 import나 배포판 이름이 아닙니다. 형식 `"0.3"`(단위를 함께 쓴 값, 등록부 물리량 이름, 형상 구성 요소마다의 `length_unit`, 코드가 붙은 진단)은 열(`thermal.steady2d`, `thermal.transient2d`: 직사각형, 재료 영역, 버전 1 블록, 축대칭 형식)과 전기 전도·Joule 가열(`electric.steady2d`, `joule.steady2d`, `joule.temperature2d`: 직사각형과 재료 영역), 역학(`mechanics.elasticity2d`, `mechanics.thermoelastic2d`: 직사각형과 재료 영역), 도파 모드(`em.modes2d`: 평면 형상과 버전 1 블록, 스칼라, 벡터, PML, 굽힘, 추적·부분공간 sweep), 직육면체 공진기(`em.cavity3d`: 진공 PEC 상자, 상자 재료, 도체 벽)에서 읽습니다. 이제 어떤 종류도 형식 0.2를 읽지 않습니다. 0.2 문서는 무엇을 대신 써야 하는지와 함께 이름을 밝혀 거부합니다(`E-FORMAT`): [문서 형식 0.3](document_format.md). 별도의 `openphysics` 배포판은 0.0.2부터 완제품으로, OpenPhysics 패키지들을 Studio와 함께 설치하고 `openphysics` 명령을 제공합니다. 모든 이름의 0.0.1은 빈 이름 예약이었습니다. 전체 개발 설치는 [저장소 설치 안내](https://github.com/fieldalgo/openphysics/blob/main/docs/locales/ko/pages/overview.md)를 참조하세요. 위 편집 가능 경로에는 모노레포 checkout이 필요합니다. 개별 sdist에는 형제 패키지나 저장소 루트가 없습니다. 내려받은 배포물을 설치할 때는 형제 의존 패키지의 로컬 배포물 경로도 함께 pip에 전달하세요.

`model_results/`에는 `summary.json`(단위를 붙인 SI 값: study 지점별 진공 파장과 유효 굴절률, 군굴절률, 메시 통계, 시간, 진단), `fields.npz`(미터 단위 절점 좌표와 모드 장), `results.png`(메시·모드·sweep), `log.txt`, 작성한 그대로의 문서(`model.json`)가 생성됩니다.

## 지원하는 문서

실행기는 문서마다 물리 항목 하나를 받습니다. `python -m simcase example <이름>`은 제공 예제를 출력하고, `-o model.json`을 붙이면 UTF-8 파일로 씁니다(Windows PowerShell 5.1의 `>`는 UTF-16으로 써서 거부됩니다). `python -m simcase example --list`는 모든 예제를 보여 줍니다.
†로 표시한 예제에는 `pip install "openphysics[cad]"`로 설치하는 3D 메셔 `meshloom`이 필요합니다([필요한 형상](../../capabilities.md#meshloom이-필요한-3d-형상)).

물리가 여럿인 예제는 [다중물리 문서](multiphysics_document.md)입니다. 대부분은 더 필요한 것이 없지만, [답이 공개된 연결 문제](coupled_problems.md) 다섯 개에는 메셔가 필요합니다:
`coupled_necked_conductor` †, `coupled_current_heated_rod` †, `coupled_heated_tube` †, `coupled_pressure_tube` †, `coupled_water_cooled_conductor` †.

| 물리 유형 | 해석 내용 | 예제 | 계약 |
|---|---|---|---|
| `em.modes2d` | 수동 흡수를 포함한 2D 도파 모드, 스칼라 또는 전체 벡터. 단일 지점과 모드 추적 파장 sweep | `soi_strip`, `slab_te_check`, `fiber`, `hadley_rib`, `hadley_rib_vector`, `vector_slab`, `vector_fiber`, `vector_slab_sweep`, `vector_fiber_subspace_sweep`, `geometry_v1_imprint_rib`, `geometry_v1_soi_strip`, `pml_bent_slab`, `pml_leaky_slab` | 이 페이지, [부분공간 추적](vector_subspace_tracking.md) |
| `em.cavity3d` | 직육면체 고유모드: 진공 PEC, 또는 손실 직육면체 재료와 도체 벽의 복소 주파수와 Q; SI JSON/NPZ 출력 | `cavity_box`, `cavity_lossy_slab`, `gallery_box_cavity` | [공진기 문서](cavity3d.md) |
| `em.driven3d` | `mesh.element_size`로 메싱한 `3d` 구성 요소에서 직사각형 TE10 포트가 있는 구동 3D 도파관: 포트 산란 행렬(exp(−iωt)), 요소 차수 1 또는 2 | `em_driven3d_dielectric_slab` †, `em_driven3d_inductive_window` †, `em_driven3d_matched_layer` † | [구동 도파관 문서](em_driven3d.md) |
| `em.eddy_current_axisymmetric` | `axisymmetric` 구성 요소에서 도체 회전체 위 다발 코일의 임피던스 행렬 Z = R − iωL, 주파수 하나 또는 여러 개(exp(−iωt)) | `coil_cylinder_impedance` | [축대칭 전자기 문서](em_axisymmetric.md) |
| `em.tm0_axisymmetric` | `axisymmetric` 구성 요소에서 동축·방사형 포트의 TM0 산란 파라미터, 빈 영역인 완전 도체, 선택적 열린 구(exp(−iωt)) | `tm0_coax_slab`, `published_tesla_cell` | [축대칭 전자기 문서](em_axisymmetric.md) |
| `em.electrostatics2d` | `2d` 또는 `axisymmetric` 구성 요소의 재료 영역에서 정전기: 선형 유전체 안의 지정 전위 도체(키 순서가 공유 모서리를 정함); 도체별 전하와 저장 에너지; P1 | `em_electrostatics_two_layer_capacitor`, `em_electrostatics_coax_axisymmetric`, `published_microstrip`, `em_electrostatics_board_trace` | [2D 정전기 문서](em_electrostatics2d.md) |
| `em.magnetostatics2d` | `2d`(A_z) 또는 `axisymmetric`(A_phi) 구성 요소의 재료 영역에서 선형 정자기: 전체 전류를 가진 도체, 지정 퍼텐셜(자속 벽; 키 순서가 공유 모서리를 정함); 에너지와 도체별 자속 쇄교; P1 | `em_magnetostatics_busbar_pair`, `em_magnetostatics_solenoid_axisymmetric`, `published_flat_bars` | [2D 정자기 문서](em_magnetostatics2d.md) |
| `em.transient_eddy2d` | `2d`(A_z, 전류나 전기장으로 구동하는 고체 도체) 또는 `axisymmetric`(A_phi, 전류나 전압으로 구동하는 권선 코일) 구성 요소의 재료 영역에서 정지 상태부터 시간 영역 선형 와전류: 상수·사인·표 구동 또는 집중 소자 회로, 자속 벽, BDF2 또는 후진 Euler; 시각마다 퍼텐셜·B·J·전류·구동 값·손실·에너지; P1; Studio에서 실행 | `transient_eddy_busbar_pair`, `transient_eddy_capacitor_discharge`, `transient_eddy_coil_over_plate`, `published_slot_conductor` | [2D 과도 와전류](em_transient_eddy2d.md) |
| `em.eddy_current2d` | `2d` 구성 요소의 긴 도체에서 하나 이상의 주파수에 대한 시간 조화 와전류: 위상이 있는 최댓값 전류, 자속 벽 또는 귀환 도체, 균일 외부장; 1 m당 장·손실·에너지와 임피던스 행렬; P1 또는 P2; Studio에서 실행 | `eddy_current_busbar_pair`, `eddy_current_core_loss`, `verification_slot_conductor` | [주파수에서의 2D 와전류](em_eddy_current2d.md) |
| `em.induction_heating_axisymmetric` | `axisymmetric` 구성 요소의 정상 유도 가열, 일정한 물성의 한 방향 결합: 최댓값 전류의 다발 코일 또는 균일한 축방향 자기장, 자속 벽; 지정 온도, 들어오는 열유속, 대류; 영역별 손실, 온도, 한 바퀴 전체의 열 수지; P1; Studio에서 실행 | `induction_rod_axisymmetric`, `verification_graphite_crucible` | [회전체의 유도 가열](em_induction_heating_axisymmetric.md) |
| `em.rotating_machine2d` | 축 방향 길이를 가진 회전자가 도는 2D 기계: 기계 기하 블록(각도로 섹터를 나눈 층으로 된 회전자 원판과 고정자 고리, 미끄럼 원에서 만남), 선형 철심과 자석, 전류나 전압으로 구동하거나 집중 소자 회로에 이은 권선, 고체 도체, 피치 격자 위의 회전자 속도; 시각마다 토크(Arkkio)·쇄교 자속·전압·손실·에너지; P1 | `machine_slotless_4pole` | [2D 회전기](em_rotating_machine2d.md) |
| `em.rotating_machine_static2d` | 같은 기계를 권선 전류를 상수로 두고 회전자 각도로 정자기 훑기: 각도마다 코깅 토크·쇄교 자속·에너지·공에너지; P1 | `machine_cogging_12s8p` | [2D 회전기](em_rotating_machine2d.md) |
| `electrochemistry.secondary2d` | `2d` 성분의 재료 영역에서 1차 또는 2차 전류 분포: 옴 전해질, Butler–Volmer·선형 전극과 다공성 전극; 전극마다의 전류, 전하 균형, 최대 과전압; P1 | `electrochemistry_secondary_cell` | [2D 전기화학](electrochemistry2d.md) |
| `electrochemistry.tertiary2d` | 3차 분포: Nernst–Planck(전기적 중성)이나 지지 전해질 속 희박 화학종, 정상 또는 과도, 다공성 전극과 분리막; 화학종 균형; P1 | `electrochemistry_binary_layer`, `electrochemistry_porous_transient` | [2D 전기화학](electrochemistry2d.md) |
| `em.electrostatics3d` | `3d` 구성 요소에서 정전기: 선형 유전체 안의 지정 전위 도체(바깥 면; 키 순서가 공유 절점을 정함); 도체별 전하, 저장 에너지, 선택적 맥스웰 정전 용량 행렬; P1 | `em_electrostatics3d_layered_plate`, `em_electrostatics3d_spherical_capacitor` † | [3D 정전기 문서](em_electrostatics3d.md) |
| `em.electrostatic_actuation2d` | `2d` 구성 요소에서 접지 전극으로 당겨지는 탄성 전극: 견디는 전압, 그 한계가 풀인인지 표면 잔물결인지, 전압마다 변위·전기력·전하; P2 | `em_actuated_beam`, `em_rippling_layer` | [정전 구동 문서](em_electrostatic_actuation2d.md) |
| `em.transient_electroquasistatic2d` | `2d` 또는 `axisymmetric` 구성 요소의 재료 영역에서 전압을 건 뒤의 전도와 분극: 시각마다 재료가 만나는 곳의 전하, 도체마다 나른 전하, 전도 전류, 손실, 에너지; P1 | `em_charging_two_layer_insulation` | [2D 준정전 문서](em_electroquasistatic2d.md) |
| `em.electroquasistatic2d` | 같은 것을 주파수마다: 전류, 손실, 두 도체 사이의 임피던스와 병렬 R·C와 tan δ, 어드미턴스 행렬; 자기 유도 없음; P1 | `em_lossy_bead_axisymmetric` | [2D 준정전 문서](em_electroquasistatic2d.md) |
| `em.transient_electroquasistatic3d` | `3d` 구성 요소의 `em.transient_electroquasistatic2d`, 도체는 `em.electrostatics3d`와 같음: 시각마다 계면 전하, 나른 전하, 전도 전류, 손실, 에너지; P1, 절점 75,000개까지 | `em_charging_layered_plate3d` | [3D 준정전 문서](em_electroquasistatic3d.md) |
| `em.electroquasistatic3d` | 같은 것을 주파수마다: 전류, 손실, 임피던스, 여러 도체의 컨덕턴스와 정전용량; P1, 절점 75,000개까지 | `em_electrode_pair3d` † | [3D 준정전 문서](em_electroquasistatic3d.md) |
| `em.charged_particles3d` | `3d` 구성 요소 하나를 지나는 전하 입자: 같은 문서에서 지정 전위로 푼 정전기장이나 균일 전기장, 균일 자기장; 벽은 멈추거나 튀기거나 내보냄; 경로, 경계별 도착 개수·시각·속력; Studio에서 열고 실행하며 고치지는 않음 | `tracing_electron_gap`, `tracing_proton_cyclotron`, `verification_plate_lens` † | [3D 입자·광선 추적](tracing3d.md) |
| `flow.particles3d` | `3d` 구성 요소 하나를 지나는 항력 받는 작은 구: 같은 문서에서 푼 Stokes·Navier–Stokes 유동이나 균일 유속, 중력·부력과 균일 전기력; 벽은 멈추거나 튀기거나 내보냄; 경로, 경계별 도착 개수·시각·속력; Studio에서 열고 실행하며 고치지는 않음 | `tracing_settling_duct`, `verification_settling_spheres` | [3D 입자·광선 추적](tracing3d.md) |
| `em.rays3d` | 영역마다 실수 상수 굴절률을 가진 `3d` 구성 요소 하나를 지나는 기하광학 광선: 굴절, 전반사, 거울; 면 법선이나 매끈하게 한 법선; 광선 경로, 끝점, 경계별 광로 길이; Studio에서 열고 실행하며 고치지는 않음 | `tracing_glass_ball_rays` †, `verification_ball_lens` † | [3D 입자·광선 추적](tracing3d.md) |
| `flow.stokes2d` | `2d` 또는 `axisymmetric` 구성 요소의 재료 영역에서 정상 크리핑(Stokes) 유동: 지정 속도(키 순서가 공유 모서리를 정함), 견인, 체적력; Taylor–Hood P2–P1 | `flow_channel_post`, `flow_pipe_axisymmetric` | [2D 유동 문서](flow2d.md) |
| `flow.navier_stokes2d` | 같은 문서에 `mass_density`를 더한 정상 Navier–Stokes 유동: Stokes 유동에서 시작하는 Picard, 이어서 Newton | `flow_lid_cavity`, `flow_pipe_pressure_loss` | [2D 유동 문서](flow2d.md) |
| `mechanics.plasticity3d` | `3d` 구성 요소 하나의 미소 변형 소성을 하중계수 경로(부하, 제하, 반전)를 따라 풂(모든 하중에 하나, 또는 하중마다 하나): 선형 경화 J2(von Mises), Chaboche, Drucker–Prager, 지지, 지정 변위, 견인력, 게이지 압력, 체적력; P1 또는 10절점 사면체 | `plasticity_bar_cycle`, `plasticity_chaboche_cycle`, `plasticity_soil_triaxial`, `plasticity_load_cases` | [3D J2 소성 문서](mechanics_plasticity3d.md) |
| `mechanics.hyperelasticity3d` | `3d` 구성 요소 하나의 압축성 Neo-Hookean·Mooney–Rivlin·Ogden 재료 대변형 정적 풀이(사하중, 하중 걸음): 지지, 지정 변위, 공칭 견인력, 체적력; P1 또는 10절점 사면체 | `hyperelastic_block_stretch` | [3D 초탄성 문서](mechanics_hyperelasticity3d.md) |
| `mechanics.contact3d` | `3d` 구성 요소 하나의 분리된 몸체 사이, 또는 몸체와 평행 이동하는 강체 평면·구 사이의 마찰 없는 또는 (하중 경로를 따른) Coulomb 마찰 미소 변형 접촉, 미소 미끄럼 또는 대미끄러짐: 지지, 지정 변위, 견인력, 게이지 압력, 체적력; 모르타르, 능동 집합 또는 준평활 Newton; P1 | `contact_sphere_on_block`, `sliding_block_on_plane`, `two_blocks_sliding` † | [3D 접촉 문서](mechanics_contact3d.md) |
| `mechanics.finite_strain_plasticity3d` | `3d` 구성 요소 하나의 대변형 J2(von Mises) 소성을 하중계수 경로를 따라 풂(F = Fe Fp, 로그 탄성 변형률): 재료별 항복 응력과 선형 등방 경화, 지지, 지정 변위, 사하중 공칭 견인력, 체적력; 기본은 평균 팽창을 쓰는 10절점 사면체, 곡면 구형 공동 | `finite_plasticity_bar_stretch`, `finite_plasticity_cavity_block` † | [3D 대변형 소성 문서](mechanics_finite_plasticity3d.md) |
| `semiconductor.steady2d` | `2d` 구성 요소 하나의 정상 2D 드리프트–확산(Poisson과 전자·정공 연속, Boltzmann 통계, 영역별 상수 이동도, SRH와 Auger): 반도체와 절연체 재료의 rect 영역(ni, cm^2/(V s)나 m^2/(V s)의 이동도), 1/cm^3나 1/m^3의 영역별 도핑 또는 erf 접합 분포, 변이나 변의 구간에 놓인 ohmic과 게이트 접촉, I–V 스윕을 위한 전압 목록; 텐서 격자로 메시(엔진의 박스 방법은 Delaunay 메시가 필요함) | `semiconductor_pn_diode`, `semiconductor_mos_capacitor`, `published_silicon_diode` | [2D 반도체 문서](semiconductor2d.md) |
| `mechanics.contact2d` | `2d` 구성 요소 하나에서 평면(평면 응력·변형률) 탄성 몸체의 마찰 없는 또는 Coulomb 마찰 접촉: 분리된 몸체 사이 또는 강체 직선·원기둥과, 하중 경로(하중 계수와 강체 평행 이동)를 따른 미소 또는 대 미끄럼; 지정 변위, 견인력, 체적력; 모르타르, 능동 집합; P1 | `contact_cylinder_on_block`, `sliding_cylinder_on_block`, `published_pressed_cylinders`, `published_roller_on_block` | [2D 접촉 문서](mechanics_contact2d.md) |
| `mechanics.explicit_dynamics3d` | `3d` 구성 요소 하나의 양해법 유한 변형 동역학(중앙 차분, 집중 질량, P1 사면체; Neo-Hookean, Mooney–Rivlin, Ogden 또는 선형·Voce·표 경화의 J2 소성): 재료마다 E, ν, ρ, 영역별 초기 속도와 변위, 지지, 상수·사인·표 구동의 변위와 속도 지정, 구동으로 크기를 바꾸는 표면력과 체적력, 질량 비례 감쇠, 움직일 수 있는 마찰 강체 평면과 구; 실행 전에 안정 시간 간격·걸음 수·비용을 추정하고, 실행 뒤에 에너지 수지와 침투를 확인 | `explicit_bar_impact`, `explicit_sphere_indentation`, `explicit_taylor_bar` †, `published_taylor_cylinder` † | [3D 양해법 동역학 문서](mechanics_explicit3d.md) |
| `mechanics.phase_field_fracture2d` | `2d` 구성 요소 하나의 준정적 상장(phase-field) 취성 파괴를 하중계수 경로를 따라 풂: AT1 또는 AT2, 인장–압축 분할, 기본값 없는 길이 척도와 인성, 지정 변위와 견인력, 곧은 초기 균열; 단계마다 손상, 변위, 경계별 반력, 에너지 | `phase_field_edge_crack` | [상장 파괴 문서](mechanics_phase_field_fracture2d.md) |
| `mechanics.laminate_damage2d` | 실험 단계: 윤곽이 자유롭고 구멍이 있어도 되는 평평한 적층판을 한 변으로 부서질 때까지 면내에서 당김; 파손 모드마다 파괴 에너지, 냉각, 대칭; 경로의 힘, 첫 손상, 층별 손상 | `laminate_damage_strip`, `laminate_damage_open_hole` | [적층판 손상](mechanics_laminate_damage2d.md) |
| `mechanics.phase_field_fracture3d` | `3d` 구성 요소 하나의 준정적 상장(phase-field) 취성 파괴를 하중계수 경로를 따라 풂: AT1 또는 AT2, 인장–압축 분할, 기본값 없는 길이 척도와 인성, 지지, 지정 변위와 견인력, 평면 다각형 초기 균열; 풀이 전에 저장 크기와 실행 비용을 추정; 단계마다 손상, 변위, 경계별 반력, 에너지 | `phase_field_edge_crack3d` | [3D 상장 파괴 문서](mechanics_phase_field_fracture3d.md) |
| `flow.stokes3d` | `3d` 구성요소 하나의 정상 크리핑(Stokes) 유동: 지정 속도(공유 모서리는 키 순서), 견인력, 체적력; Taylor–Hood P2–P1 사면체, 직접 풀이 | `flow_duct_stokes3d` | [3D 유동 문서](flow3d.md) |
| `flow.navier_stokes3d` | 같은 문서에 `mass_density`를 더한 정상 Navier–Stokes 유동: Stokes 유동에서 시작하는 Picard, 이어서 Newton | `flow_duct_navier_stokes3d`, `flow_duct_navier_stokes3d_gmres` | [3D 유동 문서](flow3d.md) |
| `thermal.conjugate2d` | 2D 재료 영역의 정상 공액 열전달: 같은 문서에서 유체 영역의 유동(Stokes 또는 Navier–Stokes)을 먼저 풀고, 이어 유체와 고체의 온도를 한 방향으로 풂; 일정 물성, 층류, 부력 없음 | `conjugate_chip_channel`, `published_conjugate_channel` | [공액 열전달 문서](conjugate_heat.md) |
| `thermal.transient_conjugate2d` | 2D 공액 열전달의 시간 변화: 유체 영역의 정상 유동을 한 번 풀고, 초기 온도에서 시작해 주어진 시각마다 유체와 고체의 온도를 구함; 일정 물성, 층류, 부력 없음 | `transient_conjugate_channel` | [과도 공액 열전달](transient_conjugate_heat.md) |
| `thermal.conjugate3d` | 같은 것을 `3d` 구성 요소 하나에서(Taylor–Hood 유동, P1 또는 P2 온도, 직접 풀이) | `conjugate_block_duct3d` †, `published_conjugate_square_duct` † | [공액 열전달 문서](conjugate_heat.md) |
| `thermal.buoyant2d` | 2D 재료 영역의 정상 층류 자연 대류(Boussinesq): 유체 영역의 유동과 유체·고체의 온도를 함께 풀며 중력 연속법을 씀; 서로 떨어진 유체 부분(이중 유리)은 저마다 압력 수준을 가짐 | `buoyant_cavity`, `buoyant_double_glazing`, `published_thick_wall_cavity` | [부력 유동 문서](buoyant_flow.md) |
| `thermal.buoyant3d` | 같은 것을 `3d` 구성 요소 하나에서(`thermal.conjugate3d`의 경로), 열률은 W; 해석기는 크기로 고름(엔진의 한도인 미지수 68,981개까지 희소 LU, 그 위로 154,457개까지 PyAMG를 쓰는 GMRES) | `buoyant_cube3d`, `buoyant_double_glazing3d` | [3D 문서의 자연 대류](buoyant_flow3d.md) |
| `thermal.transient_buoyant2d` | 2D 재료 영역의 시간에 따른 층류 자연 대류(Boussinesq): 균일한 BDF2 걸음으로 정지 상태에서 시작, study 시각마다의 온도·열원 표, 고른 시각의 장(field), 걸음마다의 계열과 측정점 | `transient_buoyant_cavity`, `transient_buoyant_glazing_warmup` | [과도 부력 유동 문서](transient_buoyant_flow.md) |
| `thermal.low_mach_buoyant2d` | 닫힌 2D 영역에서 온도 차이가 큰 이상기체의 정상 층류 자연 대류: 밀도 P/(R T), 밀봉된 기체가 이르는 압력, 고체는 전도 | `low_mach_hot_wall_gap` | [온도 차이가 큰 기체](low_mach_buoyant_flow.md) |
| `thermal.state_space3d` | `3d` 구성 요소의 열전도를 입력과 출력에 이름이 있는 작은 상태 공간 모델로 만듦: 온도장 대신 NumPy 파일, MATLAB 파일, FMU | `state_space_chip_plate` | [문서로 만드는 상태 공간 모델](state_space3d.md) |
| `mechanics.state_space3d` | `3d` 구성 요소의 진동을 강체 인터페이스, 이름이 있는 입력과 출력, 필요한 진동수로 정한 작은 상태 공간 모델로 만듦 | `state_space_arm` | [문서로 만드는 상태 공간 모델](state_space3d.md) |
| `flow.transient_navier_stokes2d` | `flow.navier_stokes2d` 문서(평면)의 과도 Navier–Stokes 유동: 과도 study, 초기 속도, 시간표 경계값; BDF2와 단계별 Newton; 경계별 유량과 벽 힘 이력 | `transient_channel_startup`, `published_square_cylinder_shedding` | [과도 유동 문서](transient_flow.md) |
| `flow.transient_navier_stokes3d` | `flow.navier_stokes3d` 문서로 `3d` 구성 요소에서 같은 계산 | `transient_duct_startup3d`, `published_duct_startup` | [과도 유동 문서](transient_flow.md) |
| `fsi.steady2d` | `2d` 구성 요소 하나의 정상 유체-구조 상호작용: 이름으로 준 고체 영역, 평면 변형률 St. Venant–Kirchhoff 고체와 움직이는 유체 메시의 Navier–Stokes, 지정 속도와 지정 변위, 변위 탐침, 유체 힘, 연성 반복 수 | `fsi_flap_steady` | [유체-구조 문서](fsi2d.md) |
| `fsi.transient2d` | 같은 문서의 과도 계산: 정지 상태에서 시작, 시간표 지정 속도, 고체 밀도와 체적력, 에너지와 경계면 일률 이력, 경계면 일률 점검 | `fsi_flap_startup` | [유체-구조 문서](fsi2d.md) |
| `flow.richards2d` | 토양의 2D 변포화 유동(Richards 방정식), 정상 또는 과도, 깊이 1 m당: 영역별 van Genuchten–Mualem·Gardner 토양, gravity_direction, 지정 수두, 유입 유속과 비(중력 방향 mm/h), 자유 배수와 침출면, 전환하는 대기 경계(담수·증발 한계가 있는 비와 증발)와 수위, 초기 수두 또는 지하수면, 녹은 용질(`solute` 블록); 단계별 물 수지, 침투·전선 경고; Studio에 없음 | `richards_rain_ditch`, `richards_dam_rain`, `richards_column_salt`, `published_water_table_recharge` | [변포화 유동](richards2d.md) |
| `flow.compressible2d` | 2D 재료 영역에서 이상기체 하나의 압축성 비점성 유동(Euler): 삼각형별 셀 평균, 모든 경계가 초음속·아음속 유입과 유출, 미끄럼 벽, 주기 중 하나; 잘못 쓴 유입·유출 조건은 이름으로 거부하거나 경고; 끝 시각까지 전진 또는 과도; 첫 걸음 전 비용 예측(headless) | `compressible_wedge_oblique_shock`, `compressible_cone_taylor_maccoll`, `compressible_conical_nozzle` | [압축성 유동](compressible_flow2d.md) |
| `flow.mhd_duct2d` | 균일 자기장 속에서 `2d` 구성 요소가 단면인 관로를 따라 흐르는 액체금속의 완전 발달 유동: 압력 기울기나 유량, 얇은·고체·완전 전도 벽, 대칭면; Hartmann 수, 전력, 층의 칸 수 | `mhd_duct_lithium_hunt`, `mhd_duct_thick_walls` | [액체금속 문서](mhd2d.md) |
| `flow.mhd2d` | 면 안에 있거나 면에 수직인 균일 자기장 속 액체금속의 정상 평면 유동, 관성은 선택: 전극, 얇은 전도 벽, 스팬 방향 전기장 | `mhd_channel_brake2d`, `mhd_pump2d` | [액체금속 문서](mhd2d.md) |
| `flow.mhd3d` | 균일한 자기장이나 자석의 끝을 지나는 상자 모양 관로 속 액체금속의 3D 정상 유동, 관성은 선택: 압력 강하와 그중 발달 몫과 3D 몫, 얇은 전도 벽, 전극, 절반·사분의 일 모델. Hartmann 수로 격자를 스스로 만듦 | `mhd_magnet_exit3d`, `mhd_magnet_entry3d` | [3D 액체금속 관로](mhd3d.md) |
| `thermal.mhd_duct2d` | 균일 자기장 속에서 관로를 따라 흐르는 액체금속의 온도: 입구에서 먼 곳, 입구에서부터, 또는 부력이 있는 수직 관로; 벽 열유속, 온도가 하나이거나 지정된 벽, 발열원과 유동 자신의 발열; Nusselt 수, 발달 길이, 임계 가열 | `mhd_duct_heat_side_wall`, `mhd_duct_heat_entry`, `mhd_duct_heat_upward` | [액체금속 관로의 열](mhd_duct_heat2d.md) |
| `mechanics.elastohydrodynamic_contact` | 볼, 롤러, 기어 접촉의 유막: 두 물체의 반지름, 하중, 표면 속도, 제품 자료의 기름과 온도; 막, 압력, 가장 얇은 막과 거칠기의 비; 열을 켜면 선 접촉의 마찰과 온도 | `ehl_ball_on_race`, `ehl_roller_on_flat`, `ehl_sliding_rollers` | [윤활 접촉 문서](elastohydrodynamic_contact.md) |
| `electric.steady2d` | 정상 전기전도: 균질 직사각형, 또는 형상 블록의 재료 영역 | `electric_rectangle` | [JSON/CLI](electric_joule.md) |
| `joule.steady2d` | 상수 물성 정상 Joule heating: 균질 직사각형, 또는 재료 영역 | `joule_rectangle` | [JSON/CLI](electric_joule.md) |
| `joule.temperature2d` | 온도 의존 정상 Joule heating | `joule_temperature` | [JSON/CLI](electric_joule.md) |
| 영역이 있는 `joule.temperature2d` | 이름 있는 재료 영역의 온도 의존 정상 Joule heating(재료마다 상수 또는 `linear_resistivity` 전기전도도) | `joule_temperature_regions` | [영역 문서](electric_joule.md#재료-영역-온도-의존-joule-가열) |
| `electric.steady3d` | `3d` 구성 요소 하나의 정상 DC 전도, `joule.steady3d`의 전도에서 열 풀이를 뺀 것: 재료마다 상수 σ 하나, 고정 전위; 단자 전류, 저항, Joule 전력 밀도 | `electric_strip3d` | [3D 전기 전도](electric_steady3d.md) |
| `joule.steady3d` | `3d` 구성 요소 하나의 같은 메시에서 정상 DC 전도 후 J·E에 의한 정상 열전도: 단방향 연성, 재료마다 상수 σ 하나, 고정 전위·온도, 내향 열유속·대류 | `joule_strip3d`, `published_current_heated_wire` † | [3D Joule 가열](joule_steady3d.md) |
| `joule.transient3d` | 같은 문제의 시간 풀이(후진 오일러). 전압이 걸린 동안 가열하며, 전기 전도도는 온도에 따라 바뀔 수 있음 | `joule_strip_warmup3d` | [과도 3D Joule 가열](joule_transient3d.md) |
| `thermoelectric.steady3d` | `3d` 구성 요소 하나에서 직류 전도와 열전도를 함께 풀이, 제베크·펠티에·톰슨 효과 포함: σ, k, S는 상수나 온도 표, 고정 전위, 단자 전류, 외부 저항 하나, 영역 사이의 접촉 저항 | `thermoelectric_contact_cooling`, `thermoelectric_couple_cooler` †, `thermoelectric_generator_leg`, `verification_thermoelectric_generator` † | [열전 소자](thermoelectric3d.md) |
| `thermoelectric.transient3d` | 같은 문제의 시간 풀이(후진 오일러), 계단 전류(펄스 냉각) | `thermoelectric_pulse_cooling`, `verification_peltier_pulse` | [열전 소자](thermoelectric3d.md) |
| `em.induction_heating3d` | `3d` 구성 요소 하나의 정상 유도 가열: 다발 솔레노이드 코일이 3D 와전류(최저차 Nédélec)를 구동하고 그 시간 평균 손실이 같은 메시를 한 방향으로 가열; 재료마다 상수 σ·μr·k, 고정 온도, 내향 열유속·대류 | `induction_rod_in_solenoid` † | [3D 유도 가열](em_induction_heating3d.md) |
| `em.magnetostatics3d` | `3d` 구성 요소 하나의 3D 정자기(최저차 Nédélec): 직류 전류의 다발 솔레노이드 코일과 자속 벽 단자 사이 고체 도체; 선형 μr, Frohlich 또는 표 B-H 곡선(포트 하나), 선형 영구 자석; B, H, 에너지, 쇄교 자속, 인덕턴스 행렬 | `magnetostatics_iron_rod_in_solenoid` † | [3D 정자기와 와전류](em_magnetic3d.md) |
| `em.eddy_current3d` | 주파수 하나에서 `3d` 구성 요소 하나의 시간 조화 3D 와전류: 같은 코일과 도체를 실수 전류 진폭으로, 재료마다 상수 σ·μr; σE, B, 손실 밀도, 포트 임피던스 R − iωL | `eddy_current_coaxial_line` † | [3D 정자기와 와전류](em_magnetic3d.md) |
| `em.transient_eddy3d` | `3d` 구성 요소 하나에서 정지 상태부터 시간 영역 3D 와전류: 같은 코일과 도체를 전류나 전압(코일은 저항을 거쳐)으로, 상수·사인·표 구동 또는 집중 소자 회로에 연결; BDF2 또는 후진 Euler; 시각마다 B, σE, 포트 전류·전압, 손실, 에너지; Studio에 없음 | `published_felix_brick` †, `transient_eddy3d_coaxial_line_sine` †, `transient_eddy3d_rod_step` †, `transient_eddy3d_saturable_rod_inrush` † | [3D 과도 와전류](em_transient_eddy3d.md) |
| `em.moving_conductor3d` | `3d` 구성 요소 하나에서 정적 자기장 속 도체의 정상 상태 운동: 직류 코일이나 균일한 거는 자기장 아래 전도 영역의 이동과 회전, J = σ(E + v × B); 움직이는 몸마다 로런츠 힘·토크·손실, B, J, 속도, 요소 Péclet 수; 엔진의 Péclet·자속 벽·표피층·벽의 상 진단을 결과에; Studio에 없음 | `moving_conductor3d_plate_under_coil`, `moving_conductor3d_rotating_sphere` †, `moving_conductor3d_falling_magnet` † | [3D 정상 상태 움직이는 도체](em_moving_conductor3d.md) |
| `mechanics.elasticity2d` | 균질 직사각형의 정적 선형탄성: 평면응력·평면변형률, 변별 변위 성분, 직교좌표계 변 traction, 상수 체적력 | `elastic_plate` | [JSON/CLI](mechanics2d.md) |
| `mechanics.thermoelastic2d` | 변별 상수 경계 데이터의 정상 열전도 후 같은 메시의 열응력, 전체 변 traction | `thermoelastic_bar` | [JSON/CLI](mechanics2d.md) |
| 영역이 있는 `mechanics.elasticity2d` | 이름 있는 재료 영역의 정적 선형탄성(E·ν는 재료 표에서), 영역 열전도와 같은 경계 이름의 변위·직교좌표계 traction·계기압 | `elastic_regions` | [영역 문서](mechanics2d.md#재료-영역과-이름-있는-경계) |
| 영역이 있는 `mechanics.thermoelastic2d` | 영역 열전도 후 같은 메시에서 재료별 E·ν·α의 열응력 | `thermoelastic_regions` | [영역 문서](mechanics2d.md#재료-영역과-이름-있는-경계) |
| `mechanics.modes3d` | 지지된 `3d` 구성 요소 하나의 가장 낮은 고유진동수와 질량 정규화 모드 형상: 재료별 E·ν·밀도, `"fixed"`·`"roller"` 지지, 1–100 모드, P1 사면체, [링크·스프링·점 질량](mechanics_connections3d.md) | `motor_bracket_modes` †, `modes_arm3d` | [3D 고유진동수](mechanics_modes3d.md) |
| `mechanics.buckling3d` | 지지된 `3d` 구성 요소 하나가 자기 하중의 예응력 아래에서 갖는 가장 낮은 양의 선형 좌굴 하중 배수와 모드 형상: 재료별 E·ν, `"fixed"`·`"roller"` 지지, 견인력·게이지 압력·체적력, 1–100 모드, P1 사면체 | `buckling_column` | [3D 선형 좌굴](mechanics_buckling3d.md) |
| `mechanics.topology3d` | 지지된 `3d` 구성 요소 하나에서 고체 재료 하나의 최소 순응도 위상 최적화: SIMP, 물리 반지름 밀도 필터, 최적성 기준 갱신, 고정 지지, 견인력·체적력, 부피 분율; 마지막 밀도·변위·순응도 이력, P1 사면체 | `topology_cantilever3d` | [3D 위상 최적화](mechanics_topology3d.md) |
| `mechanics.topology2d` | 빈 특징을 둘 수 있는 `2d` 구성 요소 하나에서 고체 재료 하나의 최소 순응도 위상 최적화, 평면 응력 또는 변형률: SIMP, 물리 반지름 밀도 필터, 최적성 기준 갱신, 성분별 지지, 견인력·체적력, 부피 분율; 깊이 1미터당, P1 | `topology_cantilever2d` | [2D 위상 최적화](mechanics_topology2d.md) |
| `mechanics.cohesive2d` | `2d` 구성 요소 하나의 두 영역 사이 계면의 응집 영역 박리, 평면 응력 또는 변형률: 이중선형 혼합 모드 법칙(강도, G_Ic, G_IIc), 계면을 따른 초기 균열, 성분별 지지, 경계의 하중·제어 패턴, 되돌림을 포함한 제어 변위 경로; 걸음별 힘·손상·에너지, 깊이 1미터당, P1 | `cohesive_double_cantilever_beam` | [2D 박리](mechanics_cohesive2d.md) |
| `mechanics.cohesive3d` | `3d` 구성 요소 하나의 두 층 사이 계면의 응집 영역 박리: 같은 법칙, 영역 쌍으로 주는 초기 균열, `fixed`와 `roller` 지지, 경계의 하중·제어 패턴, 되돌림을 포함한 제어 변위 경로; 걸음별 힘·손상·넓이·에너지, 폭을 나눈 띠의 박리 길이; 10절점 사면체 | `cohesive3d_double_cantilever_beam` †, `cohesive3d_end_loaded_split` †, `verification_peeled_beam` † | [3D 박리](mechanics_cohesive3d.md) |
| `mechanics.crack3d` | 등방 재료 하나인 상자 안의 평면 균열 하나에서 앞면을 따른 J, K_I, K_II, K_III: 표면·묻힌 타원(대칭면으로 절반이나 1/4도 가능), 또는 폭 전체를 지나는 균열. 메시는 실행이 만들고, `"fixed"`·`"roller"` 지지, 견인력과 게이지 압력을 받으며, 범위 안에서 Newman–Raju 식을 K_I과 함께 냅니다. 폭 전체, 원형, 표면 균열의 [피로 수명](crack_life.md)은 요청하면 구합니다. P2 사면체 | `surface_crack_plate`, `verification_surface_crack_half_circle`, `verification_surface_crack_semi_ellipse` | [상자 안의 균열](mechanics_crack3d.md) |
| `mechanics.homogenization2d` | 재료 영역의 `2d` 구성 요소로 그린 주기 단위 셀의 유효 평면 강성(3 × 3), 평면 변형률 또는 응력: 전체 셀 또는 거울 복사한 1/4 셀; P1 | `homogenization_fiber_composite` | [균질화 문서](homogenization.md) |
| `mechanics.homogenization3d` | 주기 `3d` 셀 또는 거울 복사한 1/8 셀의 유효 강성(6 × 6); P1 사면체 | `homogenization_layer_stack` | [균질화 문서](homogenization.md) |
| `thermal.homogenization2d` | 같은 `2d` 셀의 유효 면내 열전도도(2 × 2), 재료마다 상수 k 하나 | `homogenization_via_sheet` | [균질화 문서](homogenization.md) |
| `thermal.homogenization3d` | 같은 `3d` 셀의 유효 열전도도(3 × 3) | `homogenization_copper_via3d` † | [균질화 문서](homogenization.md) |
| `flow.darcy2d` | 깊이 1 m당 다공성 매질의 정상 다르시 유동: 직사각형 또는 버전 1 `2d` 구성 요소(영역, 불투수 구멍, 변의 일부 태그); 영역별 등방·텐서 투수율, 중력, 지정 압력과 유입 유속; P1 또는 P2; 태그별 유량과 수지; Studio에 없음 | `porous_sheet_pile_seepage` | [다공성 매질](porous2d.md) |
| `flow.darcy_transient2d` | 같은 형상에서 저류가 있는 과도 다르시 유동: 상수 또는 시간 표 경계 값, BDF2 또는 후진 Euler; 시각마다 압력과 속도, 유량과 저류 부피 이력; Studio에 없음 | `porous_drained_layer`, `porous_drained_layer_step` | [다공성 매질](porous2d.md) |
| `mechanics.poroelasticity2d` | 평면 변형의 준정적 Biot 압밀, 완전 결합(Taylor–Hood): 변마다 지지와 표면력, 배수면, 상수 또는 시간 표 값, 중력; 시각마다 변위·응력·간극수압, 반력·평균 변위(침하)·유출 이력; Studio에 없음 | `porous_terzaghi_column`, `published_strip_load_consolidation` | [다공성 매질](porous2d.md) |
| `mechanics.plate2d` | 직사각형 문서의 정적 판: 등방 Reissner–Mindlin 판, 또는 등방·직교 이방 층의 적층(신장–굽힘 결합, 균일 온도); 고정·단순 지지 변, 균일 압력, 격자 꼭짓점의 점하중; 층의 파손 기준 | `plate_mindlin_square`, `plate_angle_ply_clamped`, `plate_laminate_reserve`, `plate_shelf_two_supports` | [판과 쉘](mechanics_shell.md), [적층](mechanics_laminate.md) |
| `mechanics.shell3d` | 중립면이 평면·원통·구면에 옮긴 직사각형인 정적 쉘(평면 면): 등방, 또는 재료 축이 있는 적층; 변마다 고정 성분, 균일 압력·표면력, 점하중; 층의 파손 기준과 층 강성 저감 스터디 | `shell_scordelis_lo_roof`, `shell_cross_ply_panel`, `shell_laminate_cylinder`, `shell_ply_discount_panel` | [판과 쉘](mechanics_shell.md), [적층](mechanics_laminate.md) |
| `mechanics.shell_large_displacement3d` | 같은 쉘이 큰 변위와 큰 회전에서 좌굴과 뛰어넘기를 지나 따라가는 경로: 커지는 하중이나 `held` 값, 호장법이나 주어진 하중 계수, 선택하는 결함(`imperfection`); 상태마다의 안정성, 극한점, 분기점(탄성 재료) | `shell_roof_snap_through` | [큰 처짐의 쉘](shell_large_displacement3d.md) |
| `mechanics.plate_modes2d` | 가장 낮은 고유진동수(같은 판). 층마다 밀도 | `plate_modes_square` | [판과 쉘의 진동수와 좌굴](mechanics_shell_modes.md) |
| `mechanics.plate_buckling2d` | 균일한 면내 힘을 받는 같은 판의 선형 좌굴 하중 계수와, 힘을 뒤집으면 더 일찍 좌굴하는지 | `plate_shear_buckling`, `verification_plate_shear_buckling` | [판과 쉘의 진동수와 좌굴](mechanics_shell_modes.md) |
| `mechanics.shell_modes3d` | 가장 낮은 고유진동수(같은 쉘) | `shell_modes_panel` | [판과 쉘의 진동수와 좌굴](mechanics_shell_modes.md) |
| `mechanics.shell_buckling3d` | 하중(방향 고정 압력, 표면력, 점하중, 변의 선하중)의 정적 상태에서 같은 쉘이 갖는 선형 좌굴 하중 계수 | `shell_cylinder_buckling`, `verification_long_cylinder_buckling` | [판과 쉘의 진동수와 좌굴](mechanics_shell_modes.md) |
| `mechanics.frame3d` | 곧은 부재로 된 3D 골조의 선형 정적 해석(이름 붙은 절점·단면·부재의 골조 기하 블록): Timoshenko 보와 트러스 부재, 끝 해제, 잡은·지정한 성분, 절점 힘과 모멘트, 국소·전역 축의 선 하중, 중력, 온도 하중; 부재 안 처짐, 단면력, 정확한 최대 굽힘 응력, 반력 | `frame_cantilever_tip_load`, `frame_portal_lateral_load`, `published_portal_frame` | [3D 골조](frame3d.md) |
| `mechanics.frame_modes3d` | 같은 골조의 고유진동수(일관 질량) | `frame_beam_modes` | [3D 골조](frame3d.md) |
| `mechanics.frame_buckling3d` | 같은 골조가 하중의 정적 상태에서 갖는 선형 좌굴 하중 계수 | `frame_column_buckling`, `published_hinged_column`, `published_l_frame`, `published_sway_frame` | [3D 골조](frame3d.md) |
| `mechanics.frame_large_displacement3d` | 같은 골조가 큰 변위와 큰 회전에서 따라가는 정적 경로(방향이 고정된 절점 힘, 평면 골조의 고정축 모멘트), 하중 제어 또는 호 길이법; 한계점과 분기점, E-PATH-STOPPED와 함께 남기는 멈춘 경로, 가장 큰 섬유 응력(탄성 재료) | `frame_lee_large_displacement` | [대변위 골조](frame_large_displacement3d.md) |
| `mechanics.response_spectrum3d` | 지지가 흔들리는 `3d` 구성 요소 하나의 최대 변위·응력·반력·밑면 전단력을 설계 응답 스펙트럼에서 구함: 가장 낮은 모드들을 SRSS나 CQC로 합치고, 누락 질량 보정을 더할 수 있음. P1 사면체 | `response_spectrum_cantilever` † | [응답 스펙트럼](mechanics_response_spectrum3d.md) |
| `mechanics.random_vibration3d` | 지지가 랜덤 가속도 밀도로 흔들리는 `3d` 구성 요소 하나의 RMS 변위·가속도·응력과, 이름을 준 절점의 응답 밀도: 모드 중첩, P1 사면체 | `random_vibration_cantilever` † | [랜덤 진동](mechanics_random_vibration3d.md) |
| `mechanics.prestressed_modes3d` | 정적 하중이나 정상 온도장의 응력이 걸린 `3d` 구성 요소 하나의 가장 낮은 고유진동수: 정적 풀이의 지지를 따로 줄 수 있음, P1·P2 사면체 | `prestressed_modes_tension_bar`, `verification_tensioned_microbeam` | [정적 하중을 받는 고유진동수](mechanics_prestressed_modes3d.md) |
| `mechanics.prestressed_harmonic3d` | 정적 하중이나 정상 온도장의 응력이 걸린 `3d` 구성 요소 하나의 조화 응답: 변하지 않는 하중과 조화 하중 두 벌, Rayleigh 감쇠, P1·P2 사면체 | `prestressed_harmonic_tension_bar` | [정적 하중을 받는 조화 응답](mechanics_prestressed_harmonic3d.md) |
| `mechanics.rotating_modes3d` | 회전수 1–100개로 도는 `3d` 구성 요소 하나의 진동수, 증가율, 선회 방향과 임계 회전수, 한 회전수에서의 모드 형상: 정적 형상은 작은 변위나 큰 변위로 풂, P1·P2 사면체 | `rotating_overhung_rotor`, `rotating_blade_oblique`, `verification_rotating_blade_edgewise`, `verification_rotating_blade_flapwise` | [도는 구성 요소의 진동](mechanics_rotating_modes3d.md) |
| `mechanics.cyclic_modes3d` | 똑같은 조각 N개로 된 바퀴의 고유진동수를 조각 하나의 메시로, 조화 지수별로: 멈춘 상태와 회전수 1–100개, 모든 조각에 똑같은 하중과 온도 상승. 조각은 층으로 쌓아 만듦, P1·P2 사면체 | `cyclic_fan_modes`, `cyclic_heated_ring_modes` | [한 조각으로 푸는 바퀴](mechanics_cyclic3d.md) |
| `mechanics.cyclic_elasticity3d` | 똑같은 조각 N개로 된 바퀴의 정적 변위와 응력을 조각 하나의 메시로: 원심력, 모든 조각에 똑같은 하중, 날개 하나에 준 힘이나 축에 수직인 무게처럼 조각마다 다른 하중. P1·P2 사면체 | `cyclic_fan_blade_force` | [한 조각으로 푸는 바퀴](mechanics_cyclic3d.md#static-loads) |
| `mechanics.harmonic3d` | 지지된 `3d` 구성 요소 하나가 주파수 1–100개에서 같은 위상의 하중에 내는 정상 조화 응답: 재료별 E·ν·밀도, `"fixed"`·`"roller"` 지지, 견인력·게이지 압력·체적력, Rayleigh 감쇠, 복소 변위·응력·반력, P1 사면체 | `harmonic_plate` | [3D 조화 응답](mechanics_harmonic3d.md) |
| `mechanics.vibroacoustic3d` | 영역이 탄성 고체와 음향 유체인 `3d` 구성 요소 하나의 주파수 1–100개 연성 조화 응답: 재료로 고체·유체 구분, 고체에 지지·하중, 유체에 압력·법선 속도·임피던스, Rayleigh 감쇠, 복소 변위·압력, P1 사면체 | `vibroacoustic_plate_cavity` | [3D 음향–구조 연성 응답](mechanics_vibroacoustic3d.md) |
| `mechanics.vibroacoustic_exterior3d` | 무한 유체 속 고체 `3d` 구성 요소 하나의 진동과 방사·산란음, 주파수 1–100개: 고체만 메시로 나눔, 하중과 입사 평면파, 지지는 선택, 표면과 바깥 점의 음압, 방사 파워와 음향 파워 레벨, P1·P2 사면체 | `vibrating_block_in_water` | [무한 유체 속의 고체](mechanics_vibroacoustic_exterior3d.md) |
| `acoustics.pressure3d` | 영역이 모두 유체(재료별 밀도·음속)인 `3d` 구성 요소 하나의 주파수 1–100개 정상 음압: 경계별 지정 압력·바깥 법선 속도·비음향 임피던스, 나머지 면 강체, 이름 붙은 영역의 점성·열 손실이 있는 좁은 관과 틈, 복소 압력, P1 사면체 | `acoustic_duct`, `acoustic_narrow_slit_duct`, `perforated_tube_3d`, `porous_impedance_tube` | [3D 음향](acoustics3d.md) |
| `acoustics.modes3d` | 같은 유체 공동의 가장 낮은 고유 주파수와 압력 모드, 강체 또는 압력 해제 면, 모드 1–100개, 각 모드는 가장 큰 \|p\|가 1 Pa이 되게 비례 조정 | `acoustic_box_modes` | [3D 음향](acoustics3d.md) |
| `mechanics.transient3d` | 지지된 `3d` 구성 요소 하나가 정지에서 계단 하중을 받을 때의 과도 응답, 연구 시각 2–2001개에서 평균 가속도 Newmark: 재료별 E·ν·밀도, `"fixed"`·`"roller"` 지지, 견인력·게이지 압력·체적력, Rayleigh 감쇠, 시각마다 변위·속도·가속도·응력·반력·에너지, P1 사면체 | `transient_plate` | [3D 과도 응답](mechanics_transient3d.md) |
| `piezoelectric.static3d` | 지지된 `3d` 구성 요소 하나의 정적 압전: 재료별로 메시 축의 전체 `c^E`·`e`·`eps^S` 텐서, `"fixed"`·`"roller"` 지지, 전압 전극과 부유 전극, 견인력·게이지 압력·면전하·체적력; 변위·전위·응력·전기장·전기 변위·전극 전하, P1 또는 10절점 사면체 | `piezoelectric_bimorph`, `published_piezoelectric_strip` † | [3D 압전](piezoelectric_static3d.md) |
| `piezoelectric.modes3d` | `3d` 압전 구성 요소 하나의 공진·반공진: 단자 전극을 단락(`f_r`)·개방(`f_a`)한 고유 진동수를 번호로 짝짓고 모양의 MAC로 확인, 짝마다 유효 결합 `k_eff`; 무손실, P1 또는 P2 사면체 | `piezo_thickness_resonator` | [압전 모드](piezoelectric_modes3d.md) |
| `piezoelectric.harmonic3d` | `3d` 압전 구성 요소 하나의 무손실 조화 응답, 주파수 1~1000개: 복소 변위·전위·반력 진폭, 전극 전하, 구동 전극 하나의 어드미턴스·임피던스; 감쇠 없는 공진에서의 엔진 거부는 주파수에서 보고; P1 또는 P2 사면체 | `piezo_thickness_admittance` | [압전 조화 응답](piezoelectric_harmonic3d.md) |
| `mechanics.elasticity3d` | `3d` 구성 요소 하나의 하중 아래 정적 응력, 열 없음: `"fixed"`·`"roller"` 지지, 견인력, 평면의 게이지 압력, 균일한 체적력, [볼트·이음·링크·스프링](mechanics_connections3d.md), P1 사면체 | `bolted_plates` †, `elastic_arm3d` | [3D 하중 응력](mechanics_elasticity3d.md) |
| `mechanics.thermoelastic3d` | `3d` 구성 요소 하나의 정상 열전도 후 같은 메시의 선형 열응력: `"fixed"`·`"roller"` 지지, 하중 없음, P1 또는 10절점(`element_order: 2`) 사면체, 크기 제한 직접 풀이 | `thermoelastic_bimetal3d`, `circuit_board_cooling` | [3D 열응력](mechanics_thermoelastic3d.md) |
| `moisture.transient3d` | `3d` 구성 요소 하나가 흡수하는 수분(Fick 법칙): 균일한 초기 상대 습도와 바깥 면에 유지하는 습도, 불투과 재료, 저장 시각과 따로 주는 풀이 간격 `maximum_step`, P1 사면체 | `verification_moisture_plate`, `moisture_compound3d` | [3D 수분과 팽윤](moisture3d.md) |
| `mechanics.hygrothermal3d` | 같은 확산 후 저장 시각마다 팽윤 응력, 단독 또는 균일한 온도 변화와 함께: 등방·직교이방성 재료, `"fixed"`·`"roller"` 지지, 하중 없음, P1 또는 10절점 사면체 | `hygrothermal_strip3d` | [3D 수분과 팽윤](moisture3d.md) |
| `mechanics.transient_thermoelastic3d` | `3d` 구성 요소 하나의 과도 열전도(`thermal.transient3d`의 키) 후 같은 메시에서 연구 시각마다 준정적 열응력, 분해 한 번: `"fixed"`·`"roller"` 지지, 하중 없음, P1 사면체. 요청하면 그 사이클의 [피로 수명](fatigue_life.md) | `fatigue_power_cycle` † | [3D 과도 열응력](mechanics_transient_thermoelastic3d.md) |
| `thermal.steady2d` | 균질 직사각형 정상 열전도: 변 Dirichlet, 단열, 상수 외향 열유속·대류 | `thermal_slab`, `thermal_mixed`, `thermal_boundary`, `verification_radiating_bar`, `layered_wall` | [정상 열전도](thermal_steady2d.md), [경계조건](thermal_steady_boundary2d.md) |
| 영역이 있는 `thermal.steady2d` | 이름 있는 재료 영역의 정상 열전도: 배경 위 도형, 재료 표, 영역 경계를 따르는 메시 | `thermal_regions` | [영역 문서](thermal_regions2d.md) |
| `thermal.transient2d` | 균질 직사각형 과도 열전도: 후진 Euler, 명시 시간, 상수 또는 표본 변 Dirichlet, 단열, 상수 외향 열유속·대류 | `transient_thermal_uniform`, `transient_thermal_boundary`, `gallery_heated_plate` | [과도 열전도](thermal_transient2d.md) |
| 영역이 있는 `thermal.transient2d` | 이름 있는 재료 영역의 과도 열전도, 재료별 열전도율·열용량 | `transient_thermal_regions` | [영역 문서](thermal_regions2d.md) |
| `species.transport2d` | 재료 영역의 희석 화학종과 질량작용 반응: 화학종별 확산, 상수 속도 또는 문서가 먼저 푸는 Stokes/Navier–Stokes 흐름(한 방향), 반응 차수와 단위를 대조하는 속도 상수, 표면 반응, 물질 전달과 플럭스; 정상 또는 TR-BDF2; 화학종별 수지(headless) | `species_tubular_reactor`, `species_channel_stokes_reactor`, `published_absorbing_channel`, `published_hires`, `published_pollu` | [화학종 수송](species_transport2d.md) |
| `flow.thin_film2d` | Reynolds 방정식의 얇은 막: 공동이 있는 기름(기본은 질량 보존), 미끄럼이 있는 정상 기체, 진동하는 판 아래 눌리는 기체; 균일·계단·선형·저널 간격; 하중, 마찰, 측면 유량, 자세각과 Sommerfeld 수, 압착막의 강성과 감쇠(화면 없음) | `thin_film_journal_bearing`, `thin_film_thrust_pad`, `thin_film_squeezed_plate`, `published_journal_bearing` |
| `thermal.participating_radiation2d` | 재료 영역의 흡수·방출·산란 매질에서 정상 전도와 회색 복사: P1 또는 구분종좌표, 벽마다의 방사율, 대칭선; 벽마다의 순복사와 에너지 수지(headless) | `participating_gas_slab`, `participating_furnace_square`, `participating_fibrous_insulation` | [매질 속 전도와 복사](participating_radiation2d.md) |
| `acoustics.thermoviscous2d` | 벽의 점성·열 손실이 있는 한 가지 기체의 소리, `2d` 또는 `axisymmetric`: 주파수마다 선형화한 전체 식 또는 경계층 벽 조건. 손실, 임피던스, 투과 손실을 주고 벽을 분해하지 못하면 경고함. 영역에 다공성 흡음재를, 영역 사이에 타공판을 넣을 수 있음(headless) | `thermoviscous_slit`, `thermoviscous_microphone_gap`, `thermoviscous_resonator`, `porous_lined_duct`, `perforated_absorber`, `perforated_lined_duct`, `screen_absorber`, `bonded_film_absorber`, `thermoviscous_muffler` | [열점성 음향](acoustics_thermoviscous2d.md) |
| `thermal.phase_change2d` | 엔탈피법으로 녹음·얼음: 직사각형 위의 재료 하나, 또는 녹는 재료와 녹지 않는 고체가 함께 있는 재료 영역; 고체·액체 k와 c, 잠열, 녹는점 또는 혼합 범위; 영역별 액체 비율, 잠열·현열(headless) | `phase_change_neumann_strip`, `phase_change_paraffin_in_aluminium`, `published_freezing_square` | [상변화](thermal_phase_change2d.md) |
| `thermal.phase_change3d` | `3d` 구성 요소 하나에서 엔탈피법으로 녹음·얼음: 녹는 영역과 녹지 않는 영역, `thermal.transient3d`의 형상과 경계, study 시각마다의 벽 온도, 상수 열유속·대류·복사·열원; 영역별 액체 비율, 잠열·현열, 녹은 부피(headless) | — | [3D 상변화](thermal_phase_change3d.md) |
| `thermal.steady3d` | 버전 1 형상 블록의 `3d` 구성 요소 하나에서 정상 열전도: 고정 온도와 체적 열원, 나머지 외곽 면은 단열 | `thermal_chip_stack3d` | [3D 정상 열](thermal_steady3d.md) |
| `thermal.transient3d` | `3d` 구성 요소 하나의 과도 열전도: P1 사면체, 후진 Euler, 명시 시간, 균일 초기 온도와 같은 상수 고정 온도, 내향 열유속, 대류, 선택적 켜짐·꺼짐 구간이 있는 체적 열원 | `thermal_chip_warmup3d` | [3D 과도 열](thermal_transient3d.md) |

Studio는 2D 광학 모델을 편집·실행하고, 직사각형이거나 재료 영역이 있는(Studio 영역 한도 안의) 정상·과도 열전도 문서의 전용 화면을 제공하고, 재료 영역이 있는 `joule.steady2d`·`joule.temperature2d` 문서를 Joule route에서 실행하며([Studio](electric_joule.md#studio-영역-문서), 작업 공간의 [Joule 가열 애플리케이션](workspace.md#이름-붙은-영역의-joule-가열)), 2D 경로는 공진기·기계해석 문서를 거절하고 형상·메시·재료 sweep이 없습니다. 작업 공간의 다중물리 모델은 정상 열전도를 광학 모드에 연결합니다. 같은 페이지가 전기전도, 열, 열응력의 3D 사슬도 실행합니다([3D 사슬](workspace.md#3d-사슬-전기전도--열--열응력)). 3D 보기는 `thermal.steady3d`, `thermal.transient3d`, `mechanics.rotating_modes3d`, `joule.steady3d`, `mechanics.thermoelastic3d` 문서와 그 밖에 `mechanics.topology3d`, 좁은 관로가 있는 `acoustics.pressure3d`, 열전 두 종류를 실행하고([Studio 3D](studio_3d.md)), 작업 공간의 CAD 문서는 자체 열·전기·Joule·구조 study와 매개변수 sweep을 갖습니다([Studio CAD](cad_support.md)). `em.cavity3d`는 손실 직육면체 재료를 받습니다.

## 문서

```json
{
  "openphysics": "0.3",
  "name": "SOI strip waveguide 500 x 220 nm",
  "geometry": {
    "length_unit": "um", "depth": null,
    "domain": {"xmin": -1.5, "xmax": 1.5, "ymin": -1.2, "ymax": 1.2},
    "background": {"material": "physmat:SiO2"},
    "shapes": [
      {"name": "core", "type": "rect", "x": -0.25, "y": 0.0, "w": 0.5, "h": 0.22, "material": "physmat:Si",
       "element_size": "0.02 um"}
    ]
  },
  "materials": {"myglass": {"refractive_index": 1.5}},
  "physics": {
    "em1": {"type": "em.modes2d", "formulation": "vector", "vacuum_wavelength": "1.55 um", "mode_count": 2,
            "effective_index_threshold": 1.45,
            "boundary": {"left": "pec", "right": "pec", "top": "pec", "bottom": "pec"}}
  },
  "mesh": {"element_size": "0.25 um",
           "grading": {"position": ["0 um", "0.11 um"], "near": "0.02 um", "far": "0.16 um",
                       "refinement_distance": "1 um"}},
  "study": {"type": "sweep", "parameter": "physics.em1.vacuum_wavelength",
            "values": {"unit": "um", "values": [1.4, 1.45, 1.5, 1.55, 1.6, 1.65, 1.7]}}
}
```

`geometry.length_unit`은 형상과 영역 숫자의 뜻을 정합니다. 그 밖의 모든 길이는 자기 단위를 함께 씁니다(`"1.55 um"`, `"1550 nm"`, `"1.55e-6 m"`. 진공 파장은 nm, um, m를 받습니다). 단위 없는 차원 값은 거절합니다(`E-UNIT-MISSING`). `depth`는 `null`(단면)입니다. 라이브러리 재료는 physmat의 정확한 이름으로 씁니다(`"physmat:Si"`). 접두어 없는 이름은 `materials`의 로컬 기록이며, 그 `refractive_index`는 숫자, `{"n": .., "k": ..}`(exp(−iωt)에서 n + i k: k ≥ 0은 흡수, 음수 k는 `E-GAIN`으로 거절), 또는 분산 모델입니다. `physics`는 이름 있는 물리의 맵이고 sweep 매개변수는 그중 하나를 지정합니다. 결과는 exp(−iωt)의 SI입니다: 절점 좌표와 진공 파장은 미터, 전파 손실은 dB/m입니다.

CLI 요약, 저장 그림, Studio 형상/메시/결과 라벨은 구성 요소의 길이 단위(또는 `display_units.length`)를 사용합니다. 바뀌는 것은 라벨이지 저장 숫자가 아닙니다. 내장 재료 미리보기는 미터 단위 진공 파장을 받고 돌려줍니다. `em.modes2d`의 형상·메시·모드 풀이는 문서가 선언한 단위와 관계없이 마이크로미터(커널 기준틀, exp(+iωt))에서 합니다. 모든 길이는 정확한 값에서 한 번 마이크로미터로 바꾸고(`float(exact × 10⁶)`), 결과는 마이크로미터 값에 1e-6을 곱해 SI로 돌려주며 모든 복소 값은 한 번 켤레를 취합니다. 그래서 같은 소자를 `nm`, `um`, `m`로 써도 숫자가 같은 십진수이면(예: 1550 nm, 1.55 um, 1.55e-6 m) 비트 단위로 같은 메시와 결과를 냅니다(P2-5). 되돌린 값은 커널의 마이크로미터 double에 1e-6을 곱한 값입니다(`"0.22 um"`으로 쓴 2.2e-07은 `resolved_inputs`에서는 2.2e-07이지만, 커널 값으로 계산한 결과에서는 2.1999999999999998e-07입니다). schema는 여러 항목을 표현할 수 있지만 현재 runner는 정확히 하나만 요구하고 연성·다중물리 실행을 거절합니다.

형상은 `rect`, `circle`, `polygon`입니다. 뒤의 형상이 앞의 형상을 잘라내며 남는 부분은 background가 채웁니다(Boolean 처리는 shapely). 다른 형상과 겹치지 않는 원은 정확한 원으로 메시를 만듭니다. 재료는 `materials`의 로컬 기록이거나 정확한 이름으로 쓴 physmat 내장 재료(`"physmat:Si"`, `"physmat:SiO2"`, `"physmat:Au"`, ...)이며, 내장 재료의 분산은 sweep의 각 파장에 자동 적용됩니다. `study.parameter`는 `physics.` 아래의 기존 점 경로여야 합니다. 파장은 `physics.<name>.vacuum_wavelength`이고 값은 태그 배열(`{"unit": "um", "values": [...]}`)입니다. 메시를 한 번만 만들기 때문에 형상·메시·재료 sweep은 거절합니다. 파장을 sweep하면 군굴절률도 얻습니다. 단일 study는 `results.group_index`로 같은 메시에서 세 번 풀어 이를 얻습니다([단일 study의 군굴절률](group_index.md)).

광학 모드 물리는 `em.modes2d`의 `scalar`(TE 슬랩 모드에는 정확하고 2D 고대비 코어에는 근사) 또는 단일 지점·추적 파장 sweep의 전체 `vector`입니다. 제공 예제 `soi_strip`은 `vector`를 씁니다. 이런 코어에서 스칼라 근사는 크게 어긋납니다. 같은 문서를 `scalar`로 풀면 1.55 um에서 n_eff가 2.444가 아니라 2.611입니다. 저대비 Hadley 리브에서 `hadley_rib`(스칼라)은 자기 메시에서 출판값과 4e-5 차이지만 메시를 세분화하면 멀어지고(0.65배에서 1.4e-4), `hadley_rib_vector`는 출판값보다 2.0e-4 낮고 세분화하면 다가갑니다(0.65배에서 1.1e-4). 두 경로 모두 수동 흡수를 받습니다. 부호·복소 출력·단위·선택은 [흡수 모드](lossy_modes.md)를 참고하세요. 스칼라 경계는 `pec`(장 = 0) 또는 `pmc`(자연)입니다. 벡터 PEC는 접선 전기장과 Ez를 고정하고 PMC는 자연 경계입니다. 이들은 서로 다른 장 조건이므로 스칼라 슬랩의 정식화만 바꿔도 다른 편광을 선택할 수 있습니다.

### 벡터 장과 단일 지점 study

```bash
python -m simcase example vector_slab -o vector.json
python -m simcase run vector.json -o vector_results
```

`vector_slab`은 전기 측벽으로 TE 군을 선택하는 220 nm 유전체 슬랩입니다. TM 군에는 좌우 경계를 `pmc`로 바꾸세요. `vector_fiber`는 축퇴 상대를 포함해 여섯 장을 요청합니다.

물리 항목에는 `"formulation": "vector"`와 유한 양수 `effective_index_threshold`가 필요합니다. 이 무차원 수는 선택 파장에서 유도모드 탐색 구간의 사용자가 지정한 하한입니다. 단순 비대칭 슬랩에는 기판/덮개 굴절률 중 큰 값을, 광섬유에는 외부 클래딩 굴절률을 쓰세요. 일반 구조에는 더 높은 유효 굴절률의 슬랩/복사 채널이 있어 그에 맞는 하한이 필요할 수 있습니다. 상한은 메시의 최대 재료 굴절률입니다. 최소 재료 굴절률에서 자동 추론하지 않습니다.

실수·유한·양수 유전율의 등방 비자성 유전체만 지원합니다. 최대 굴절률 근처에서 모드를 탐색하고 열린 구간 `(effective_index_threshold, n_max)`으로 거른 뒤 n_eff 내림차순으로 정렬합니다. 발견 모드가 `mode_count`보다 적으면 실제 개수와 로그 경고를 반환하며, 0개면 오류입니다. 이는 제한된 탐색이지 모든 유도모드를 찾았다는 증명이 아닙니다. 유한 PEC/PMC 계산벽은 열린 경계가 아니므로 형상에 대해 메시 수렴과 영역 여백을 모두 확인하세요.

독립 지점에는 `"study": {"type": "single"}`을 사용하세요. 파장 sweep에는 아래 분리 모드 추적 계약이 필요하며 다른 벡터 sweep은 거절합니다.

`RunResult.mode_fields`는 스칼라 결과의 절점 스칼라 장을 담고 벡터 결과에서는 비어 있습니다. 벡터 데이터는 `RunResult.vector_fields`에 있으며 study 지점마다 공개 `VectorField` 객체 하나가 있습니다(SI, exp(−iωt)).

| 속성 | 형상 | 의미 |
|---|---|---|
| `edges` | `(edges, 2)` | 작은 노드 인덱스에서 큰 인덱스로 향하는 노드 쌍 |
| `transverse` | `(edges, modes)` | 미터 단위의 횡방향 전기장 선적분 |
| `longitudinal` | `(nodes, modes)` | Ex/Ey 대비 위상을 포함하는 복소 Ez |
| `electric` | `(triangles, modes, 3)` | 삼각형 중심의 복소 Ex/Ey/Ez |

각 모드는 하나의 공통 척도, 즉 중심점 최대 `|E| = 1`을 사용합니다. 진폭은 상대값이며 V/m 또는 정규화 전력이 아닙니다. 모든 성분은 이 척도를 공유하고 이 무손실 모드의 Ez는 횡방향 장과 직교 위상입니다. 중심값은 요소별로 유지되어 경계면 불연속을 보존합니다. 원시 변/절점 계수는 다른 곳에서 복원할 수 있도록 유한요소 장을 유지합니다.

벡터 `fields.npz`는 `edges`, `unnormalized_electric_field_line_integral`(m), `unnormalized_electric_field_z`, `unnormalized_electric_field`(x, y, z; 단위 1)를 담으며 세 장 배열에는 앞쪽 study 지점 축이 추가됩니다. `numpy.load(..., allow_pickle=False)`로 읽습니다. 벡터 데이터에는 스칼라 `unnormalized_mode_field`가 없습니다. archive와 summary의 `field_representation="vector-edge-nodal-v2"`가 이 구성을 식별합니다. summary metadata에는 `mode_count`, `returned_mode_count`, 정규화, `field_units`(모든 배열의 단위, `node_coordinates`는 m)가 포함됩니다. 모든 `em.modes2d` 결과(스칼라·벡터)는 저장 파일 배치 `field_layout="em-modes2d-p1-node-centroid-v2"`(P1 절점 장, 벡터 결과는 요소중심 전기장을 더함), 미터 단위 `node_coordinates`, `vacuum_wavelength`(m, study 지점마다 하나), `effective_index`(손실이 있거나 PML이면 복소, Im n_eff ≥ 0이 손실), `study_parameter`(sweep 경로, 단일 지점이면 `""`)를 기록하며, 다른 슬롯의 sweep은 `study_values`를 더합니다. subspace sweep은 대신 `field_layout="em-modes2d-subspace-raw-v2"`를 기록합니다. 단위 일괄 변경 전에 저장한 결과(배치 `-v1`)는 내보내기 도구가 이름을 밝혀 거절합니다.

### 모드 후처리

PML이 없는 모든 스칼라·벡터 `em.modes2d` 결과는 study 지점 `p`와 모드 `m`마다 세 개의 배열을 추가로 저장합니다. 값은 커널 기준틀(마이크로미터 메시, exp(+iωt))에서 [`galerkin.mode_overlap`](../galerkin/mode_overlap.md)으로 계산한 뒤 exp(−iωt)의 SI로 한 번 바꾼 것입니다. 면적은 1e-12를 곱하고 복소 값은 켤레를 취합니다(`simcase.mode_postprocessing`이 정확한 절차를 적고, `tests/simcase/test_modes_postprocessing.py`가 저장값이 그 호출을 한 번 변환한 값임을 확인합니다):

| 키 | 모양 | 의미 |
|---|---|---|
| `unnormalized_mode_power`(벡터, W) 또는 `unnormalized_mode_field_square_integral`(스칼라, m^2) | `(points, modes)` | 벡터: 저장 장을 V/m로 읽은 복소 Poynting 적분 `P = 1/2 int (E x H*) . z dA`(`vector_power`, `k0 = 2 pi / wavelength`, `mu_r = 1`); 스칼라: `int |phi|^2 dA`(`scalar_power`, 실수) |
| `confinement_factor` | `(points, modes, regions)` | `region_names` 순서의 영역별 에너지 비율 `int_R Re(eps_r) |E|^2 / int Re(eps_r) |E|^2`(`confinement_factor`); 스칼라: `int_R |phi|^2 / int |phi|^2`. 행의 합은 1 |
| `unnormalized_field_overlap` | `(points, modes, modes)` | m^2 단위의 `<E_a, E_b> = int conj(E_a) . E_b dA`(`overlap_matrix(..., "field")`, Hermitian; 스칼라: `scalar_overlap`); 대각은 `int |E|^2 dA`이며 스칼라 결과에서는 제곱 적분과 같음 |
| `coupling_efficiency` | `(points, modes)` | `results.mode_overlap.gaussian`이 있을 때만: Gaussian 입력의 `|<E_mode, E_in>|^2 / (<E_mode, E_mode> <E_in, E_in>)`(`interpolate_vector_field` 뒤 `coupling_efficiency`; 스칼라: 절점에서 `scalar_coupling_efficiency`) |
| `te_polarization_fraction` | `(points, modes)` | 벡터 결과만: 저장된 중심 장 `unnormalized_electric_field`에서 `f_TE = Σ_T A_T |E_x,T|² / Σ_T A_T (|E_x,T|² + |E_y,T|²)`. 창의 모든 삼각형(모든 영역)에 대해 합하고, `A_T`는 `node_coordinates`로 구한 삼각형 넓이, `x`는 문서의 수평축이며 `E_z`는 넣지 않습니다. `f_TM = 1 − f_TE`. 단위 1(레지스트리 양 `te_polarization_fraction`, 비율). 커널 호출이 필요 없어 저장 샘플을 읽는 누구나 같은 값을 얻습니다 |
| `effective_area` (m^2) | `(points, modes)` | 벡터: 같은 저장 중심 장과 삼각형 넓이로 `A_eff = (Σ_T A_T |E_T|²)² / Σ_T A_T |E_T|⁴`. 창의 모든 삼각형(모든 영역)에 대해 세 성분을 모두 써서 합하며 `|E|² = |E_x|² + |E_y|² + |E_z|²`입니다. 저장 샘플을 읽는 누구나 같은 값을 얻습니다. 스칼라: 커널 좌표계에서 `scalar_effective_area`(`(int |phi|^2 dA)^2 / int |phi|^4 dA`, P1 질량과 4차 삼각형 규칙)에 1e-12를 곱한 값. 레지스트리 양 `effective_area` |

저장 진폭은 상대값이므로 이름에 "unnormalized"가 붙습니다. 벡터 진폭을 V/m로 읽으면 `unnormalized_mode_power`는 그 장의 전력(와트)이고 `Re`는 +z로 전달되는 시간 평균 전력입니다. 저장 모드를 `sqrt(Re unnormalized_mode_power)`로 나누면 1 W를 전달하는 장이 됩니다. 무손실 모드에서는 허수부가 반올림 오차이고, 손실 모드(복소 `effective_index`)에서는 무효 전력이며 모드들은 전력 직교하지 않습니다. 한 실행의 두 모드의 `Re n_eff` 차이가 1e-3 이하이면 축퇴 쌍입니다(예: 정사각형 코어의 가장 낮은 두 모드). 쌍 안의 어떤 회전도 해이므로 각 모드의 `te_polarization_fraction`은 임의이고 쌍의 합만 정의됩니다. 두 값은 그대로 저장되며 summary의 설명이 이를 밝힙니다. 임계값이 1e-3인 까닭은 메시가 대칭 쌍을 갈라 놓기 때문입니다. 400 × 400 nm 실리콘 정사각형의 가장 낮은 두 모드는 코어 요소 크기 40~10 nm에서 1.2e-4~6.2e-4만큼 차이 나고 단조롭게 수렴하지 않는데, 이는 같은 메시의 n_eff 이산화 오차(슬랩 TE 오차 5.5e-3~7.8e-4)보다 작습니다. 그보다 가까운 두 모드는 솔버로 구별할 수 없습니다. 한계: 아주 성긴 메시에서 생길 수 있는 1e-3 초과의 메시 분리는 쌍으로 인식되지 않으며, 그때 각 모드의 비율은 메시가 고른 회전입니다. TE-like, TM-like, hybrid라는 말은 엔진이 아니라 Studio의 말입니다. 이 키는 추가일 뿐입니다. `field_layout`은 `em-modes2d-p1-node-centroid-v2` 그대로이고 다른 배열이나 키는 바뀌지 않습니다. `effective_area`는 상용 모드 솔버의 "effective area"가 쓰는 흔한 형식이며, Poynting 벡터와 `E · E`로 가중하는 Afshar와 Monro의 벡터 비선형 유효 면적(Opt. Express 17, 2298 (2009))이 아닙니다. 중심 규칙은 Whitney/P1 커널 `galerkin.kernels.effective_area(..., include_longitudinal=True)`와 같은 극한으로 수렴합니다. 모든 메시 길이를 코어 요소 크기에 맞춰 줄인 500 × 220 nm SOI 스트립에서 둘의 상대 차이는 40, 20, 10 nm에서 7.7e-4, 2.5e-4, 5.2e-5(TE-like 모드)와 1.5e-4, 6.7e-5, 1.3e-5(TM-like 모드)이고, 원판 메시의 중심에서 샘플한 x 편광 가우스 장은 링 간격 w0/32에서 π w0²를 1.7e-6까지 맞춥니다(`tests/simcase/test_mode_effective_area.py`). 축퇴 쌍의 각 모드는 쌍 안의 회전에 따라 달라지는 자기 값을 가지며 둘 다 저장됩니다. `E_z`도 합에 들어갑니다. 500 × 220 nm 스트립의 TE-like 모드에서 20 nm일 때 V12는 커널 A_eff를 `E_z`를 넣으면 0.191 µm², 빼면 0.150 µm²로 출력합니다(관측값이며 판정 기준이 아님). `confinement_factor`, `coupling_efficiency`, `te_polarization_fraction`은 무차원입니다. `summary.json`은 `mode_postprocessing` 아래에 키마다 `unit`과 `description`을 붙인 값 객체로 같은 값을 반복합니다(복소 값은 `time_convention`과 함께 `re`/`im`, `confinement_factor`는 영역 이름 포함).

선택적 문서 블록

```json
"results": {"mode_overlap": {"gaussian": {"beam_waist_radius": "0.22 um", "position": ["0 um", "0.11 um"]}}}
```

은 입력 장 `exp(-((x - x0)^2 + (y - y0)^2) / w^2)`(`w = beam_waist_radius`는 1/e 장 반지름, `position = [x0, y0]`, 각각 단위를 붙인 길이)에 대한 `coupling_efficiency`를 추가합니다. 벡터 결과에서는 x 편광 입력을 모드의 횡 장과만 비교하고, 스칼라 결과에서는 스칼라 진폭입니다. waist는 양수, 중심은 기하 창 안이어야 하며 `mode_overlap`과 `gaussian` 아래의 다른 키는 거절됩니다. 스칼라 결과에는 `te_polarization_fraction`이 없습니다. 굽힘이 없는 벡터 PML 결과는 `te_polarization_fraction`과 `effective_area`만 얻습니다. 둘은 물리 창(중심이 `physical_bounds` 안에 있는 삼각형)에서 계산하며, `mode_postprocessing`에 `integration_region: "physical_window"`가 붙습니다. 다른 PML 결과(굽힘, 스칼라)와 subspace sweep에는 이 키들이 없습니다. PML 계수는 늘린 좌표의 공변 적분이어서 창 전체의 무손실 Poynting 식이 물리 전력이 아니고, subspace 프레임은 모드가 아니기 때문입니다([PML 모드](pml_modes.md), [subspace 추적](vector_subspace_tracking.md)). VTU 내보내기는 바뀌지 않고 장만 쓰므로 후처리 값은 `fields.npz`나 `summary.json`에서 읽습니다.

Studio는 지점마다 `name="unnormalized_electric_field"`, `location="triangle_centroids"`, 성분 `x`, `y`, `z`, 단위 `1`, `time_convention`, `(modes, triangles, 3)` 형상의 별도 `real`/`imag` 배열을 가진 `vector_fields`와 미터 단위 절점 좌표를 받습니다. 스칼라 결과는 `unnormalized_mode_field`(지점마다 실수부와, 복소이면 허수부)로 오며 벡터에서는 비어 있습니다. `|E|`, `|Ex|`, `|Ey|`, `|Ez|`를 골라 공통 |E| 색 척도의 크기를 표시합니다. 저장 PNG는 |E|를 표시하고 archive는 복소 성분을 보존합니다. `VectorField.to_dict()`는 같은 JSON 안전 표시 표본을 만듭니다.

### 추적 벡터 파장 sweep

```bash
python -m simcase example vector_slab_sweep -o sweep.json
python -m simcase run sweep.json -o sweep_results
```

벡터 물리의 sweep 매개변수는 정확히 `physics.<name>.vacuum_wavelength`여야 합니다. 유한 양수 값을 적어도 세 개, 엄격한 증가 또는 감소 순서의 태그 배열로 제공해야 합니다(예: `{"unit": "nm", "values": [1450, 1500, 1550]}`). 불균등 간격도 지원합니다. 메시·재료·경계조건·`mode_count`·`effective_index_threshold`는 고정됩니다. 재료 분산은 각 파장에서 계산합니다. 고정 `effective_index_threshold`는 분산 클래딩을 포함한 **전체 구간**의 외부/슬랩 복사 채널 하한을 만족해야 합니다. 보수적인 상한 포락선은 약하게 유도된 모드를 제외할 수 있으며 시작 파장의 클래딩 값만 쓰면 나중에 원하지 않는 외부 모드를 포함할 수 있습니다.

첫 지점은 n_eff 내림차순으로 `mode_count`개 분지의 시작값을 정합니다. 이후 지점에서는 추가 유도 후보를 탐색하고, 제곱 정규화 overlap 합을 최대화하는 전역 일대일 할당으로 해당 분지에 대응시킵니다.

```text
<E_a,E_b> = transverse_a^H M_edge transverse_b + Ez_a^H M_node Ez_b
score(a,b) = |<E_a,E_b>|^2 / (<E_a,E_a> <E_b,E_b>)
```

질량 행렬은 원래 고정 메시와 물리적인 원시 장 계수를 사용합니다. 이는 전기장 L2 연속성 척도이며 전력·에너지 overlap이 아닙니다. 하나의 공통 복소 위상이 대응 장을 이전 장과 맞추며 모든 원시 계수와 중심점 성분에 적용됩니다. 서로 다른 고유장을 섞지 않습니다. 결과 열은 최초 분지 식별자를 유지하므로 이후 행이 n_eff 순으로 정렬될 필요는 없습니다.

선택 설정은 `study.tracking` 아래에 있습니다.

| 설정 | 기본값 | 의미 |
|---|---|---|
| `search_mode_count` | `max(2*mode_count, mode_count+4)` | 유도 후보 수 한도, `mode_count`보다 큰 정수 |
| `mode_tracking_threshold` | `0.8` | 선택된 제곱 정규화 overlap의 최솟값, `(0,1]` |
| `mode_tracking_margin_threshold` | `0.1` | 전체 할당 점수 간격의 최솟값, `(0,1]` |
| `degeneracy_tolerance` | `1e-5` | 음수가 아닌 절대 n_eff 분리 허용치 |

적용된 기본값은 이유와 함께 `summary.json`의 `defaults_applied`에 되풀이됩니다.

선택된 각 대응의 margin은 최상 전체 할당 점수와 그 대응을 제외한 최상 완전 할당 점수를 비교합니다. 대안이 없으면 `null`입니다. 설정은 수치 진단이지 오차 경계가 아닙니다. 특히 축퇴 허용치는 메시의 굴절률 정확도를 반영해야 하며, 값을 낮춘다고 물리적 축퇴 쌍이 분리되지 않습니다.

요청 개수를 유지하지 못하거나 overlap이 약하거나 할당이 모호하거나 선택 후보에 근축퇴 상대가 있으면(미선택 후보 포함) `ModeTrackingError`를 냅니다. 후보 한도를 모두 사용한 탐색에서 선택 모드가 마지막 순위여도 실패합니다. 보이지 않은 상대를 검사하려면 `search_mode_count`를 늘리세요. 탐색은 제한돼 있으며 전체 스펙트럼의 증명이 아닙니다. 차단을 가로지르는 연속 추적은 미구현입니다. 광섬유의 두 HE11 상대는 하나만 요청해도 기본 추적기가 의도적으로 거절합니다. 독립 단일 study로 확인하거나 선택형 [부분공간 방법](vector_subspace_tracking.md)으로 그 span을 추적하세요.

추적 실패는 파장·원인·다음 조치를 알립니다. 수치 솔버 실패도 파장과 원인을 유지합니다. CLI는 새 결과를 쓰지 않고 0이 아닌 코드로 종료합니다. Studio는 결과 없는 실패 작업을 보고하고 이전 표시 장을 지웁니다. 부분 군굴절률 배열, 누락 모드를 채운 값, 축퇴를 임의로 통과하는 분지는 반환하지 않습니다.

모든 지점이 성공하면 `group_index()`가 각 추적 열에서 `n_g = n_eff - wavelength * d(n_eff)/d(wavelength)`를 끝점 포함 2차 유한차분으로 계산합니다(커널의 마이크로미터 파장에서 계산하므로 어느 길이 단위에서도 같습니다). 기존 스칼라 미분 동작은 그대로이나, 차단된 스칼라 모드는 예외입니다: β² ≤ 0이면 풀이가 n_eff = 0(제곱근을 0에서 자른 채움 값)을 내므로, 그 값을 쓰는 차분의 모든 지점에서 n_g는 null(NaN)이고 `log.txt`가 *n_g undefined at …: n_eff^2 <= 0 (cut off)*라고 밝힙니다. 예전에는 sweep이 n_g = 0을 냈습니다. **메시/영역과 파장 간격 수렴을 모두 확인하세요.** 높은 끝점 overlap만으로 성긴 표본 사이의 회피 교차나 차단을 배제하거나 미분 정확도를 인증할 수 없습니다.

`RunResult.mode_tracking`과 `summary.json.mode_tracking`은 `method="electric-l2-assignment-v1"`, 해석된 설정, 지점별 후보 수·선택된 1부터 시작하는 후보 순위·overlap·할당 margin을 담습니다. 시작 지점의 overlap/margin은 `null`입니다. 후보 순위는 분지 식별자가 아닙니다. Studio는 summary로 이 metadata를 받아 분지 라벨과 overlap, 모든 추적 분지의 n_g를 표시합니다.

벡터 장 구성은 `vector-edge-nodal-v2`이며 sweep 지점마다 항목 하나와 일정한 추적 모드 수를 가집니다. NPZ는 `group_index`와 Unicode 스칼라 `mode_tracking_json`을 추가합니다(`json.loads(str(array))`로 해석. 설정은 위 이름을 쓰며 이름이 바뀐 증거 키는 `minimum_principal_squared` 하나입니다). 원시 복소 장·표본·`effective_index`는 모두 추적 열 순서를 공유합니다. 스칼라와 벡터 단일 결과에는 이 추적 항목이 없습니다.

### 사용자 정의 광학 재료

사용자 재료의 `refractive_index`는 상수(`1.5`), 복소 상수 `{"n": 1.5, "k": 0.01}`(exp(−iωt)에서 n + i k: 유한 양수 n, k ≥ 0은 흡수, 음수 k는 이득이며 `E-GAIN`으로 거절), 또는 Sellmeier 모델입니다.

```json
{"glass": {"source": "coefficient reference", "refractive_index": {
  "model": "sellmeier", "constant": 1.0,
  "terms": [{"strength": 0.7, "resonance_wavelength_squared": "0.01 um^2"},
            {"strength": 0.4, "resonance_wavelength_squared": "0.04 um^2"}],
  "valid": {"vacuum_wavelength": ["0.5 um", "2 um"]},
  "reference_medium": "vacuum"
}}}
```

식은 `n² = constant + sum(strength[i] * wavelength² / (wavelength² - C[i]))`이며 `C[i]`는 `resonance_wavelength_squared`(또는 `resonance_wavelength`의 제곱; 항마다 둘 중 정확히 하나)입니다. `constant`(기본 1, `defaults_applied`에 기록)와 strength는 무차원이고 모든 길이는 단위를 함께 쓰므로 같은 모델을 nm로 쓰면 `"10000 nm^2"`, `["500 nm", "2000 nm"]`입니다. resolver는 각 값을 정확한 값에서 physmat 내부 모델 커널(`physmat.kernels`)의 마이크로미터로 한 번 환산합니다. `valid.vacuum_wavelength`는 lo > 0인 `[lo, hi]` 또는 아래가 열린 `[null, hi]`이며, `valid`를 생략하면 범위를 제한하지 않습니다. `reference_medium`은 필수이고 이번 릴리스는 `"vacuum"`만 읽습니다. `rii_formula` 모델은 이름을 밝혀 거절합니다. 모델에는 항이 적어도 하나 필요합니다. 형식 0.2 키(`n`, `k`, `sellmeier`, `A`, `B`, `C`, `range`)는 새 이름을 알려 주며 거절합니다. 잘못된 모델은 메시 생성·실행 전 문서 검증에서 실패합니다.

## Python에서 사용

```python
from simcase import Document, run
doc = Document.load("model.json")
res = run(doc)
res.effective_index      # (study points, modes); Im >= 0 is loss under exp(-i omega t)
res.vacuum_wavelength    # (study points,), metres
res.group_index()        # when sweeping the wavelength, or with results.group_index
res.propagation_loss()   # dB/m: (40 pi / ln 10) Im(n_eff) / lambda0
res.save("out/")
```

`run`은 각각 공개 API인 단계들의 조합입니다. 따라서 프런트엔드는 풀이 없이 메시를 만들 수 있고 캐시 계층은 바뀐 부분만 다시 실행할 수 있습니다. 단계 API는 SI를 씁니다.

```python
from simcase import build_mesh, solve_point, study_points
model = build_mesh(doc)                  # geometry -> mesh -> materials; model.tri.nodes in metres
eps = model.relative_permittivity(1.55e-6)   # per triangle, exp(-i omega t), at a vacuum wavelength in m
parameter, values = study_points(doc)    # ("physics.em1.vacuum_wavelength", [SI values]) for a sweep
point = doc if parameter is None else doc.with_value(parameter, values[0])
result = solve_point(model, point.si["physics"]["em1"])   # effective_index, vector_field or
                                                           # unnormalized_mode_field, in SI
```

`build_domain(doc)`은 meshine이 메시하는 종류(열, 전기 전도, 정상 줄 가열, 기계의 재료 영역과 모든 `em.modes2d` 형태)의 형식 0.3 문서를 읽고, `run`이 `meshine.generate`에 넘기는 것과 똑같은 `(Domain, namer, materials)`를 문서가 선언한 `length_unit`과 관계없이 마이크로미터 메시 기준틀로 반환합니다. galerkin이 구조 격자로 메시하는 사각형·공진기 상자 문서는 이름을 밝혀 거부하고(`E-CONTRACT`), 다른 형식의 문서도 거부합니다(`E-FORMAT`). `MeshedModel.solver_mesh`는 마이크로미터 커널 메시(내부)입니다. `run`과 `solve_point`는 모드 커널에 같은 double을 넘깁니다(`soi_strip`에서 테스트로 확인). 추적 sweep은 `search_mode_count`개 후보를 탐색하고 `solve_point`는 `mode_count`개를 요청합니다. `simcase.physics_em_modes2d.solve`와 `simcase.mode_postprocessing`은 커널 기준틀(마이크로미터, exp(+iωt))의 내부 구현이며 공개 API가 아닙니다.

`preview_mesh2d(doc)`는 풀기 전에 2D 문서를 풀 메시를 미터 단위로 `(mesh, {영역: 재료})`로 돌려줍니다. 버전 1 `2d`나 `axisymmetric` 구성 요소의 유동, 주기 셀(homogenization), 위상 최적화, 정전 구동, 정전기, 정자기, 와전류 종류를 받고(`simcase.preview.TYPES`), 다른 종류는 이름을 밝혀 거부합니다(`E-CONTRACT`). 주기 셀 문서는 셀의 4분의 1만 그렸어도 셀 전체를 돌려줍니다. 유동 문서는 이 메시의 모서리를 나눈 뒤 풉니다. Studio의 2D 물리 화면은 이것으로 실행의 크기를 확인합니다.

`prescribed_velocity_vectors(value)`는 `Document.si`의 `prescribed_velocity` 값 하나가 말하는 속도를 m/s로 모두 돌려줍니다. 일정한 벡터는 그 자신, 다 발달한 유동은 평균, 표는 그 값들이며, 시간표가 있으면 적힌 시각마다 하나씩입니다. Studio는 이것으로 Reynolds 수를 어림합니다.

`solve_with_warnings(solver, doc, …)`는 이미 있는 메시로 푸는 함수(`solve_modes3d(doc, mesh)` 등)를 부르고, 풀이가 낸 경고를 `run`처럼 문서의 진단으로 남깁니다. 푸는 함수를 직접 부르면 Python 경고로만 남습니다.

영역이 있는 열전도 문서, 영역 전기 전도·정상 줄 가열 문서, 영역 기계 문서에서는 `run`이 선택적인 메시 상한(`max_input_vertices`, `max_nodes`, `max_triangles`)도 받고, `check_mesh_limits`는 메시하지 않고 문서가 메시 생성기에 넘기는 루프 꼭짓점 수를 셉니다. 둘 다 `MeshLimitError`를 발생시킵니다. `region_complexity`는 `Document.from_dict` 전에 원시 JSON에서 도형, 원, 다각형 점, 경계 교차를 셉니다. [호출자를 위한 메시 상한](thermal_regions2d.md#호출자를-위한-메시-상한)을 참고하세요.

`run(doc, on_event=callback)`은 광학 모드 실행의 진행을 알립니다. `callback`은 고유값 탐색 직전마다 JSON 데이터 dict 하나를 받습니다.

```python
{"event": "search_started", "point": 1, "points": 1, "solve": 2, "solves": 3,
 "solve_kind": "group_index", "search": 1, "searches": 2}
```

즉 study 점 1/1, 그 점의 풀이 2/3(`results.group_index`가 있으면 점을 λ0에서 풀고 `solve_kind`는 `"study_point"`, λ0 ∓ step에서 풀고 `"group_index"`), 그 풀이의 탐색 2번 중 1번째(열린 경계는 목표 근처에서 한 번, 추가 탐색마다 한 번 더 탐색하고, 닫힌 창은 한 번 탐색)입니다. 합계는 첫 풀이 전에 정해지며, 군굴절률과 두 번째 탐색이 있는 열린 실행은 이벤트 6개를 보냅니다. 콜백은 호출한 스레드에서 동기로, 매번 새 dict로 불립니다. 반환값은 무시하고(아래의 골조 경로는 예외), 콜백이 던진 예외는 그 예외로 실행을 끝냅니다. 이벤트는 진행만 알립니다. 결과는 이벤트가 있든 없든 비트 단위로 같습니다. `PhysicsKind.accepts_on_event`가 참인 종류만 콜백을 받습니다(이 릴리스에서는 `em.modes2d`와 `mechanics.frame_large_displacement3d`). 다른 종류는 콜백 없이와 똑같이 돌고 콜백을 부르지 않습니다([공급자](providers.md) 참조). 호출할 수 없는 값은 `TypeError`입니다.

큰 변위 골조와 쉘의 실행은 경로의 수렴 상태마다 `{"event": "state_converged", "state": k, "load_factor": λ}`를 보냅니다(k = 1, 2, ...; 상태 0은 변형 전 구조). 이 이벤트에서만 반환값이 뜻을 가집니다. 비어 있지 않은 문자열을 돌려주면 경로가 그 상태 다음에 끝나고, 실행은 다른 멈춘 경로와 같이 `DocumentError` `E-PATH-STOPPED`를 일으킵니다. 수렴한 부분은 `error.partial`에, 그 문자열은 멈춘 이유(`summary()["stopped"]["reason"]`)에 담깁니다. 경로의 마지막 상태에서는 반환값을 무시합니다. `None`이나 다른 값이면 계속합니다. 이벤트 목록은 이후 릴리스에서 늘 수 있지만, 이벤트의 뜻은 바뀌지 않습니다. `multiphysics.run`에는 따로 `on_event`가 있습니다([다중물리 문서](multiphysics_document.md) 참조).

## 열전도·공진기 문서

정상·과도 열 영역 문서도 마이크로미터로 정규화한 뒤 메시합니다. 같은 수치 환경에서
동등하게 환산되는 길이 입력은 SI 메시와 필드가 동일합니다. 열 결과의 좌표는 미터이며
저장 모델은 원래 단위를 유지합니다. [열 영역 계약](thermal_regions2d.md)을 참조하세요.

[공진기 문서 계약](cavity3d.md)은 `em.cavity3d` 입력(형식 0.3: `"250 MHz"`, `"58 MS/m"`, exp(−iωt) 규약의 복소 재료), 탐색 한계, SI JSON/NPZ 결과 배치 `cavity3d-edge-v2`와 `cavity3d-edge-complex-v2`를 설명합니다.

[thermal.steady2d 계약](thermal_steady2d.md)은 균질 직사각형 정상 열전도 문서(형식 0.3: 형상 `length_unit`과 모든 값의 단위)를 설명합니다. 등록부 이름의 수치 SI NPZ 배열은 전용 결과 버전/구성을 쓰며 `allow_pickle=False`로 읽습니다. 구속 반력은 구속이 주입하는 열이며 그 음수가 외향 기여입니다. [정상 경계조건 계약](thermal_steady_boundary2d.md)은 변별 상수 내향 열유속·대류와 경계 식별자·배열을 추가합니다. 두 키를 모두 쓰지 않는 문서는 기본 쌍을 유지합니다. 지정 온도가 비어 있으면 양의 Robin 고정이 필요합니다. 입력 온도는 0 K보다 크며 계산된 음의 온도는 잘라내지 않습니다.

[`thermal.transient2d` 계약](thermal_transient2d.md)은 고정 직사각형/P1, 일관 질량/후진 Euler, 상수 k/c/Q, 명시 시간, 균일/affine 초기 온도, 변 상수/표본 지정 온도와 단열을 정의합니다. `run(Document)`는 `TransientThermalRunResult`를 반환합니다. 결과는 Nt개 frame, Nt-1개 rate, SI 단위와 버전 metadata를 갖는 JSON/비객체 NPZ 이력으로 저장합니다. 초기값을 projection하지 않고 계산된 음의 온도를 잘라내지 않습니다. 상수 내향 열유속·대류 변(정상 계약과 같은 키)은 step별 열 rate 배열 두 개와 함께 `thermal.transient2d-result-v4` / `thermal2d-transient-p1-node-cell-boundary-v2` 쌍을 저장합니다. 시간 의존 열유속/Robin, restart, 자동 연성은 지원하지 않습니다.

### 저장 출력

저장하는 실행마다 dangling symlink도 없는 새 출력 디렉터리가 필요합니다. 저장과 정리가 끝날 때까지 독점적으로 관리하세요. 정리 전에 관측된 교체에 대한 보호는 시험하지만, 소유권 확인과 unlink 사이의 외부 교체는 안전을 보장하지 않습니다. 적대적 파일시스템 경쟁과 원자적 rollback은 수용 범위 밖입니다. CI는 Linux·macOS·Windows에서 열전도 저장·I/O 견고성 검사를 실행합니다. 저장·플랫폼 한계는 각 계약을 참고하세요.

### ParaView로 보기

선택 extra `pip install "simcase[export]"`(meshio, MIT)를 설치하면
`simcase.export.export_fields("out/fields.npz", "out/view.vtu")`가 저장된 직사각형 정상
열전도(지정·단열 변, 또는 열유속·대류 변이 있는 `boundary-v3` 배치와 그 절점 배열
`outward_prescribed_`, `ambient_convective_`, `outward_convective_`, `applied_heat_rate_per_depth`),
직사각형 과도 열전도(저장된 시각 하나, `time_index`, 기본값은 마지막; 열유속·대류 변이 있는
`transient-p1-node-cell-boundary-v2` 배치는 step별 `outward_prescribed_`·`outward_convective_` 열 rate를
더함), 진공 PEC 공진기 장을 VTU 사본으로 씁니다. 정상·과도 재료 영역 배치(`-regions-v2`, 축대칭은 (r, z) 점)도 지원하며 같은 배열에 정수 셀 데이터
`triangle_regions`와 저장된 정상 flux/대류 배열을 포함합니다. 단위·영역 이름 대응·예제는
[영역 내보내기](thermal_regions2d.md#vtu와-pvd-내보내기)를 참고하세요. 전기 전도·Joule 결과
(`electric-joule2d-p1-v2`, `electric.steady2d`·`joule.steady2d`·`joule.temperature2d`의 배치; 영역
배치 `electric2d-p1-node-cell-regions-v2`, `electric-joule2d-p1-node-cell-regions-v2`,
`electric-joule2d-temperature-p1-node-cell-regions-v2`는 `triangle_regions`를 더함)는 점 데이터 `electric_potential`과 절점 `joule_power_per_depth`,
`reaction_current_per_depth`, `outward_prescribed_current_per_depth`, `residual_current_per_depth`
배열, 셀 데이터 `electric_field`, `current_density`, `electrical_conductivity`,
`joule_power_density`를 모두 SI로, FieldData `units`·`conventions` 블록과 함께 내보냅니다. Joule
결과는 `temperature`, 절점 열 배열, 셀 `heat_flux`를 더하고, `joule.temperature2d`는
`evaluation_temperature`를 더합니다. 형식 0.2 전기 배치(`electric-joule2d-p1-v1`과 두
`-regions-v1`)는 이름을 밝혀 거부합니다. 탄성 결과(`mechanics2d-p1-v2`,
`mechanics.elasticity2d`의 배치)는 점 데이터 `displacement`와 절점 `applied_force_per_depth`,
`reaction_force_per_depth`, `residual_force_per_depth` 벡터, 그리고 저장된 변형률·응력 성분을 성분
이름의 스칼라 셀 데이터(`strain_xx`, `strain_yy`, `engineering_shear_strain_xy`, `stress_xx`,
`stress_yy`, `stress_xy`)로 내보냅니다. 열탄성 결과(`thermoelastic2d-p1-v2`)는 `temperature`, 절점
열률, 열 등가·체적력·traction 힘 배열, 셀 `heat_flux`, `stress_zz`, `strain_zz`와 `thermal_strain_…`,
`elastic_strain_…` 성분을 더합니다. 둘 다 FieldData `units`·`conventions` 블록을 담습니다. 형식 0.2 역학
배치(`mechanics2d-p1-v1`, `thermoelastic2d-p1-v1`)는 이름을 밝혀 거부하며, 영역 역학 결과는 아직 내보내지
않습니다. 진공 PEC 공진기(`cavity3d-edge-v2`)는 미터 단위 `node_coordinates`와 모드마다 셀 데이터
`mass_normalized_electric_field_mode_<k>`(1/m^(3/2), 사면체 무게중심)를 내보내며 Dirichlet 절점 목록과
summary는 복사하지 않습니다. 재료와 손실 벽이
있는 공진기(`cavity3d-edge-complex-v2`)는 복소 모드마다 셀 데이터
`mass_normalized_electric_field_mode_<k>_real`과 `..._imag`(exp(−iωt) 규약의 저장된 정규화;
VTK에는 복소 배열이 없음)를, 재료는
`relative_permittivity_real`/`_imag`과 `relative_permeability_real`/`_imag`으로
내보냅니다. 주파수·Q 값·벽 전도도는 `fields.npz`와 `summary.json`에 남습니다. 둘 다 FieldData
`units`·`conventions` 블록을 담습니다. 형식 0.2 공진기 배치(`cavity3d-edge-v1`,
`cavity3d-edge-complex-v1`)는 이름을 밝혀 거부합니다. 단일 지점
도파관 모드 결과(`em-modes2d-p1-node-centroid-v2`, `em.modes2d`; exp(−iωt)의 SI)는 미터 단위
`node_coordinates` 위에 내보냅니다. 각 배열은 `fields.npz` 이름에 모드별 접미사 `_mode_<k>`(0부터)를,
복소이면 `_real`/`_imag`를 붙여 이름을 짓습니다. 스칼라 결과는 점 데이터
`unnormalized_mode_field_mode_<k>`(손실이 있거나 PML이면 복소)를, 벡터 결과는 셀 데이터
`unnormalized_electric_field_mode_<k>_real`/`_imag`(요소중심의 x, y, z, 저장된 상대 정규화로 가장
큰 요소중심 |E| = 1)와 점 데이터 `unnormalized_electric_field_z_mode_<k>_real`/`_imag`(절점 Ez)를
씁니다. 모든 모드 VTU에는 정수 셀 데이터 `regions`(summary의 `regions` 색인)와 FieldData
`units`·`conventions` 블록(복소부에는 `time_convention` 포함)이 들어갑니다.
PML 결과도 같은 배치를 쓰며, 메시와 배열은 흡수층까지 덮고 그 안의 장은 인공적입니다.
`effective_index`, `edges`, 변 선적분, 추적·open boundary 진단은 `fields.npz`에 남습니다.
study 지점이 여럿인 결과는 여기서 거절하고 `export_sweep`으로 내보냅니다. subspace 배치
`em-modes2d-subspace-raw-v2`(추적한 모드가 아닌 원시 고유쌍 열)는 둘 다 거절하며,
`field_layout` 배열이 없는 `fields.npz`도 거절합니다. 단위 일괄 변경 전에 저장한 결과
(`em-modes2d-p1-node-centroid-v1`, `em-modes2d-subspace-raw-v1`)는 이름을 밝혀 거절하므로 그 문서를
형식 0.3으로 다시 실행하세요. 2D 메시는 z = 0으로 두고
2D 벡터에는 z 성분 0을 붙입니다. 기준 결과는 여전히 `fields.npz`이며, 시각·주파수·단위는
그 파일과 `summary.json`에 남습니다. 이미 있는 VTU는 덮어쓰지 않습니다. 같은 배열을 XDMF 파일
하나로 쓸 수도 있습니다([XDMF](#xdmf와-abaqusnastran-메시)).

`export_fields`는 3D 결과인 `em.electrostatics3d`, `em.electroquasistatic3d`,
`em.transient_electroquasistatic3d`, `em.magnetostatics3d`, `em.eddy_current3d`,
`em.transient_eddy3d`, `em.moving_conductor3d`, `em.induction_heating3d`, `acoustics.pressure3d`,
`acoustics.modes3d`도 씁니다. 저장된 배열은 모두 저장된 이름과 단위 그대로, 절점 배열은 점
데이터로, 사면체 배열은 셀 데이터로 들어갑니다. 정수 셀 데이터 `tetrahedron_regions`(`conventions`
블록에 있는 `region_names`의 색인)도 함께 씁니다. 주파수나 모드마다 장이 하나씩인 배열은
`<name>_frequency_<k>`나 `<name>_mode_<k>`(0부터)로, 복소 배열은
exp(−iωt)의 `_real`과 `_imag` 둘로 나눠 씁니다. 두 부분은 봉우리 값이며 X(t) = `_real` cos ωt + `_imag` sin ωt입니다. `conventions`가
이 말과 주파수(Hz, 주파수 하나인 실행도)를 담습니다. 과도 결과는 저장된 시각 하나(`time_index`, 기본은
마지막)를 씁니다. 임피던스 행렬이나 전력처럼 포트·도체·코일·영역마다 하나인 값은 메시 위의 장이
아니므로 `fields.npz`와 `summary.json`에 남습니다. `em.charged_particles3d`, `flow.particles3d`, `em.rays3d`의 경로는
선이라서 그 까닭을 밝혀 거절합니다. 이 파일들은 meshio로 되읽어 모든 배열을 `fields.npz`와 견주어
확인했고, ParaView에서 열어 보지는 않았습니다.

과도 열전도 결과, `em.transient_eddy3d`, `em.transient_electroquasistatic3d`는
`simcase.export.export_time_series("out/fields.npz", "out/paraview")`로 저장된 모든 시각을
씁니다. `fields_00000.vtu`, `fields_00001.vtu`, …와 ParaView 컬렉션 `fields.pvd`가 생기며,
컬렉션은 저장된 각 시각(초)을 timestep으로 기록합니다. ParaView에서 `fields.pvd`를 열면
시간 컨트롤로 시각을 넘기거나 애니메이션을 재생할 수 있습니다. 각 VTU에는 그 시각에 저장된
배열만 들어가므로 step별 rate(`reaction_heat_rate_per_depth`, `residual_heat_rate_per_depth`,
`heat_storage_rate_per_depth`, 직사각형·영역 결과 모두)는 두 번째 시각부터 나타납니다. 열
VTU에는 각 배열의 SI 단위와 부호 문장을 담은 FieldData `units`, `conventions`(UInt8 배열의
UTF-8 JSON)도 있습니다. 출력 폴더는 새것이거나 비어 있어야 하며 아무것도 덮어쓰지 않습니다.
컬렉션은 VTU 파일을 상대 경로로 가리키므로 폴더째 옮겨도 됩니다. `name="heat"`로 파일 이름
앞부분을 바꿀 수 있습니다. `.pvd`는 일반 XML이라 meshio 외 의존성은 필요 없습니다.

도파관 모드 sweep은 `simcase.export.export_sweep("out/fields.npz", "out/paraview")`가
study 지점마다 VTU 하나(`fields_00000.vtu`, …, 단일 지점에서 `export_fields`가 쓰는 배열과
같음)와 컬렉션 `fields.pvd`를 씁니다. timestep은 저장된 `study_parameter`가 파장이고 값이
엄격히 단조이면(모든 벡터·PML sweep) 미터 단위의 진공 파장이고, 다른
매개변수의 스칼라 sweep이나 값이 반복·역행하는 sweep이면 지점 색인입니다. 값 자체는
`fields.npz`에 남습니다. 디렉터리·이름·rollback 규칙은 같습니다.

### XDMF와 Abaqus·Nastran 메시

`simcase.export.export_xdmf("out/fields.npz", "out/view.xdmf")`는 `export_fields`가 쓰는 모든
배치를 XDMF 3 파일 하나로 씁니다. 메시 격자 하나 위의 시간 컬렉션이며, 배열과 이름은 VTU
내보내기와 같습니다. 과도 결과는 저장된 모든 시각(초)을, 도파관 모드 결과는 모든
study 지점(`export_sweep`의 `.pvd` timestep: 미터 단위 진공 파장 또는 지점 색인)을, 그 밖의
결과는 시각 0의 한 단계를 담습니다. `simcase.export.export_cad_xdmf(record, "out/run.xdmf")`는
Studio CAD 실행 기록에 같은 일을 하며, 과도 기록이면 저장된 모든 시각을 담습니다. 고유 진동수 기록(`cad-modes-v1`)은
한 단계에 모든 모드를 점 벡터 `mode_<n>`(무차원, 크기 1)으로 담고, 진동수를 `units`, `conventions` 옆의
`frequency_hz`로 담습니다. 그 VTU(`export_cad_record`)도 같습니다. 데이터는
인라인 XML(meshio의 시계열 writer; float64를 유효숫자 17자리로 써서 정확)이므로 파일 하나로
완결되고 h5py도 HDF5 파일도 필요 없습니다. 큰 메시는 큰 텍스트 파일이 됩니다. `units`와
`conventions`는 `Domain`의 `Information` 요소 두 개이며, `simcase.export.read_field_data`가 VTU의
FieldData처럼 읽습니다. 둘 다 `simcase[export]`가 필요하고 파일을 덮어쓰지 않습니다. ParaView에서
여는 것은 여기서 확인하지 않았습니다. meshio와 XML 파싱으로 다시 읽어 확인합니다.

`simcase.mesh_formats`는 `meshine.TetMesh`(1차 사면체)를 Abaqus 입력 파일이나 Nastran bulk data로
쓰고 읽으며, 영역과 경계 태그를 보존합니다. 표준 라이브러리와 NumPy만 씁니다(extra 불필요).

```python
from simcase.mesh_formats import read_abaqus, read_nastran, write_abaqus, write_nastran

write_abaqus(mesh, "part.inp")      # *NODE, C3D4, an *ELSET per region, an *NSET and *SURFACE per tag
write_nastran(mesh, "part.bdf")     # GRID*, CTETRA (PID = region), CTRIA3 boundary faces (PID per tag)
mesh = read_abaqus("part.inp")      # a TetMesh with outward-wound faces and its interfaces
```

Abaqus 좌표는 정확히 씁니다. Nastran의 16문자 필드는 유효숫자를 9자리 이상 담고(상대 오차
5e-9 이하), 파일을 다시 읽고 쓰면 같은 바이트가 나옵니다. Nastran 이름은 `$ REGION <pid> <name>`과
`$ BOUNDARY <pid> <name>` 주석 줄에 있으며, 없으면 영역·태그 이름은 `pid<n>`입니다. Abaqus 판독기는
띄엄띄엄한 번호, `GENERATE` 집합, 요소 집합을 가리키는 `*SURFACE` 줄, 요소 집합 안의 삼각형 표면
요소(`S3`, `CPS3`, …)도 읽고, 집합이 겹치면 `read_abaqus(path, regions=[...])`로 영역 집합을
고릅니다. Nastran 판독기는 small·large·free field와 연속 줄, `1.5-3` 같은 실수를 읽습니다. 방향이
음인 사면체는 절점 순서를 바꾸고, 다른 요소 종류(`C3D10`, `C3D8R`, `CHEXA`, 10절점 `CTETRA`, …),
`*INCLUDE`, `*PART`, `*INSTANCE`, Nastran `INCLUDE`는 이름을 밝혀 거절합니다. 이름은
`[A-Za-z][A-Za-z0-9_]{0,79}`에 맞고 대소문자를 무시해도 서로 달라야 합니다. 이 파일은 해석 덱이
아닌 메시입니다. 재료·속성·하중·경계 조건은 없습니다. 문서는 이런 파일을 기하로 쓸 수 있습니다([`geometry.mesh_file`](mesh_file.md)). 판독기는 둥근 곡면을 나타낼지 모르는 평평한 면이
영역의 2 % 넘게 잘라내면 경고합니다([메시 파일의 둥근 곡면](../galerkin/mesh3d_format.md#메시-파일의-둥근-곡면)). MED·CGNS는 meshio가 h5py를 요구하므로
제공하지 않습니다. Exodus II는 아래에 있습니다.

### Exodus II 메시와 VTU 다시 읽기

`simcase.mesh_formats.write_exodus(mesh, "part.exo", times=..., point_data=..., cell_data=...)`는
`meshine.TetMesh`를 Exodus II로 쓰며, 시간에 따른 스칼라 절점·요소 변수를 함께 쓸 수 있습니다.
`read_exodus(path)`와 `read_exodus_variables(path)`가 다시 읽습니다. 영역은 각각 `TETRA` 요소 블록이고
(`eb_names`에 이름), `elem_num_map`이 메시의 사면체 순서를 보존하며, 경계 태그는 각각 측면 집합(Exodus
TETRA 측면 번호)과 절점 집합입니다. 파일은 netCDF-3(64-bit offset)이고 `scipy.io`로 쓰고 읽으므로 extra가
필요 없습니다. netCDF-4/HDF5나 CDF-5 Exodus 파일은 이름을 밝혀 거절하므로 먼저 변환하세요(예:
`nccopy -k 64-bit-offset`). 판독기는 classic netCDF-3, 합친 `coord` 좌표, 이름 없는 블록·측면 집합
(`block<ID>`, `sideset<ID>`로 이름 붙임), `TETRA4`/`TET4` 블록도 읽습니다. 방향이 음인 사면체는 절점 순서를
바꾸고, 다른 요소 종류(`HEX8`, `TETRA10`, `WEDGE6`, `TRI3`, …)와 2D 파일은 이름을 밝혀 거절합니다. 변수는
스칼라이므로 벡터는 `name_x`, `name_y`, `name_z`로 쓰세요. 쓰기 → 읽기 → 쓰기는 같은 바이트를 줍니다.

다른 판독기와의 대조는 VTK 9.5.2 Exodus 판독기와 meshio 5.3.5+netCDF4의 저장값입니다. VTK는 우리 파일을
우리와 같이 읽습니다(좌표는 float32이므로 우리 값을 float32로 반올림한 것과 일치). meshio 5.3은 절점 집합
이름과 요소 변수의 블록을 번호가 아니라 파일에 나오는 변수 순서로 짝짓습니다. 우리 파일은 변수를 크기
순으로 두므로 meshio는 일부 절점 집합에 다른 이름을 붙이고 요소 값을 다른 블록에 붙일 수 있습니다. 절점 집합
내용과 좌표는 일치합니다.

`simcase.export.read_vtu(path)`는 VTU 파일을 표준 라이브러리와 NumPy로 읽습니다(extra 불필요). 점,
셀 블록(1차 종류 vertex, line, triangle, quad, tetra, hexahedron, wedge, pyramid), 저장된 형식 그대로의
점·셀 배열, 우리 `units`·`conventions` FieldData(JSON)를 돌려줍니다. VTK와 ParaView가 쓰는 ascii, 인라인
binary, appended(raw 또는 base64) 데이터, UInt32·UInt64 헤더, zlib 압축, 두 바이트 순서를 모두 읽습니다.
다른 `VTKFile` 종류, 여러 piece, LZ4·LZMA 압축, polygon·polyhedron·2차 셀, 손상된 데이터는 이름을 밝혀
거절합니다. wedge는 VTK 절점 순서를 유지합니다(meshio 판독기는 순서를 바꿈).
VTK가 쓴 VTU 고정 파일은 VTK와 meshio 5.3.5의 저장된 판독값과 대조합니다. AppendedData 구역이 없는 고정
파일은 meshio로도 직접 읽습니다. CPython 3.13.13과 3.14.4부터(gh-145264) meshio 5.3.5는 appended 데이터를
읽지 못하므로, 모든 고정 파일의 meshio 판독값은 CPython 3.12에서 만든 저장값입니다
(`tests/simcase/reference_values/meshio/`).
`simcase.export.write_vtu(data, path)`는 `read_vtu`가 읽은 것을 `export_fields`처럼 씁니다(meshio, zlib,
FieldData 블록; `simcase[export]` 필요). 그래서 내보낸 파일을 읽고 다시 쓰면 같은 바이트가 됩니다.

### 피로 수명

`mechanics.transient_thermoelastic3d`나 `mechanics.transient3d` 문서의 `results.fatigue`는 저장된 응력 이력의
사이클을 사면체마다 세어 Miner 합과 파괴까지 반복 수를 줍니다: [피로 수명](fatigue_life.md).

### 파생값: 프로브, 적분, 플럭스, 단면

문서는 `results.derived`에 결과의 파생값을 요청할 수 있습니다. 이름을 붙인 요청의 목록이고, 요청마다
`type`은 `probe`, `integral`, `average`, `maximum`, `minimum`, `flux`, `section` 중 하나입니다. 길이는
아무 길이 단위의 양 문자열이나 미터 단위 숫자로 씁니다.

```json
"results": {
  "save_fields": true,
  "derived": [
    {"name": "T_heater", "type": "probe", "field": "temperature", "points": [["20 mm", "8 mm"]]},
    {"name": "T_plate", "type": "average", "field": "temperature", "regions": ["plate"]},
    {"name": "heater_out", "type": "flux", "field": "heat_flux", "region_boundary": "heater"},
    {"name": "mid", "type": "flux", "field": "heat_flux", "plane": {"point": ["0 m", "4 mm"], "normal": [0, -1]}}
  ]
}
```

실행은 저장한 뒤 저장된 `fields.npz`와 `summary.json`에서 요청을 계산합니다. 값마다 SI 단위를 붙여
`summary.json`의 `derived`에 씁니다(적분의 단위는 장의 단위에 m^d를 곱하고 `/m`을 약분한 것이라, `W/m^3`를
부피에서 적분하면 `W`). `run` 명령도 값을 출력합니다. `simcase derive RESULTS requests.json [--json]`은 같은
요청의 JSON 목록을 저장된 결과 폴더에서 계산합니다. MCP 서버의 `simcase_derive` 도구가 이 명령을 실행합니다.
Python API는 `simcase.derived.evaluate(path, requests)`이고, 요청은 `simcase.derived.resolve_requests`가 주는
SI 형태입니다.

요청은 `fields.npz`에 `node_coordinates`와 `triangles`(절점 3개나 6개) 또는 `tetrahedra`(절점 4개나 10개)가
있는 모든 저장 레이아웃에서 동작합니다. 장은 절점 P1/P2 배열이나 셀 배열(요소마다 상수)입니다. 영역은
저장된 `triangle_regions` / `tetrahedron_regions`입니다.

- `probe`(`points`): 절점 장은 점을 담은 요소 안에서 보간합니다(P1은 선형, P2는 6절점·10절점 기저). 셀 장은
  그 요소의 값입니다. 답에는 점마다 요소 번호가 있습니다. 사면체는 galerkin의 `coupling.transfer3d.locate`로
  찾습니다. 점을 담는 요소(무게중심 좌표 ≥ −1e-12) 중 점이 가장 깊이 있는 요소, 그다음 가장 작은 번호를
  고릅니다. 삼각형도 같은 규칙을 따릅니다. 메시 밖의 점은 거절합니다.
- `integral`과 `average`(영역 전체나 `regions`): 저장된 장에 대해 정확합니다. P1은 요소 평균을 씁니다. P2는
  사면체에서 꼭짓점 가중치 −1/20과 변 가중치 1/5, 삼각형에서 변 가중치 1/3을 씁니다. 셀 장은 값에 크기를
  곱합니다. 장 `"1"`은 크기를 줍니다. 평면 2D 결과는 단위 깊이당 값입니다(`"per_depth": true`). 축대칭 결과
  ((r, z) 점)는 가중치 2πr로 한 바퀴 전체를 적분합니다. P2 곱하기 r에 정확한 7점 5차 규칙을 씁니다.
- `maximum`과 `minimum`: 선택한 절점값이나 셀값 위에서 구하고, 위치(`at`)를 함께 줍니다. P2 장의 절점 사이
  극값은 찾지 않습니다.
- `flux`(벡터 장): 대상을 정확히 하나 고릅니다.
  - `region_boundary`(바깥쪽);
  - `interface` `[a, b]`(a에서 b로);
  - `exterior`(바깥쪽). `regions`로, 그리고 `points`에 가장 가까운 연결된 외부 면(예: 도체 하나의 표면)으로
    좁힐 수 있습니다;
  - `plane` `{point, normal}`(`regions`로 좁힐 수 있음).

  평평한 면마다 정확히 적분합니다. 자르는 평면 위에 놓인 면은 한 번만 셉니다. 법선이 가리키는 쪽 요소에서,
  또는 그 면을 가진 유일한 선택 요소에서 셉니다.
- `section`(3D, `plane`과 `output`): 평면이 요소를 자른 단면을 결과 옆에 VTU로 씁니다(`simcase[export]` 필요).
  P1 장은 정확히 자릅니다. P2 장은 10절점 사면체마다 선형 부분 사면체 8개 위에서 자르므로, P2 절점에서는
  정확하고 그 사이는 선형입니다.

벡터 장은 적분·평균·극값에 `component`(`x`, `y`, `z`, 성분 이름, `magnitude`)가 필요합니다. 절점 벡터 장의
크기는 다항식이 아니어서 최댓값과 최솟값에만 씁니다. 과도 결과의 장은 `time_index`에서 가져옵니다(기본은
마지막 저장 시각).

이름을 밝혀 거절하는 것: 메시 밖의 점, 모르는 장·영역·경계면, 절점이나 셀에 있지 않은 장, 복소 장, 플럭스에
쓴 스칼라 장, 아무것도 자르지 않는 평면, 저장 시각 범위 밖의 `time_index`, 2D 결과의 단면, 중복된 요청 이름,
모서리 요소·도심 레이아웃(공진기, 구동 도파로, 모드, 와전류, TM0). 다중물리 문서와 `results.save_fields`가
false인 문서는 `results.derived`를 거절합니다.

저장된 결과에는 이름 붙은 경계 면이 없으므로, 이름 붙은 변을 지나는 플럭스는 영역 경계, 경계면, 외부, 평면으로
구합니다. P1 `heat_flux`나 `electric_flux_density` 같은 셀 장의 플럭스는 메시에 따라 수렴하지만, 한 메시에서
요약의 절점 반력 값과 같지는 않습니다. 제공된 테스트에서 구형 축전기 코어 밖으로 나가는 플럭스는 요약 전하보다
요소 1 mm에서 20%, 0.5 mm에서 11% 작습니다.

## 브라우저 UI

`simcase.studio`는 이 스택의 선택적 프로그램 부분입니다. 왼쪽 모델 트리, 가운데 형상/메시/결과 보기, 오른쪽 속성 패널, 아래 로그로 구성됩니다. 스크립트와 같은 문서를 편집하고 로컬 서버에 같은 엔진으로 메시 생성과 실행을 요청합니다.

```bash
python -m pip install -e "packages/simcase[studio]"  # from the repository root, after the runtime install
                              # (galerkin[amg]로 PyAMG도 설치합니다. Linux aarch64, Windows ARM64, Python 3.15는 제외)
simcase-studio                # http://127.0.0.1:8765, opens the browser
simcase-studio --workspace    # experimental model workspace at /workspace
python -m simcase.studio --port 9000 --no-browser
```

Studio는 `http://127.0.0.1:<port>`나 `http://localhost:<port>`로 여세요. 서버는 다른
호스트 이름과 다른 웹 페이지가 보낸 상태 변경 요청을 거부하고, `--host`가 loopback
주소가 아니면 경고합니다. 자세한 내용은 [보안 안내](../../security.md#브라우저-studio)에 있습니다.

Studio와 `simcase` 명령은 [BLAS 스레드 하나](../../guide/execution-paths.md#blas-스레드-수)로 시작합니다. 스레드를 늘리는 것이 나은 때와
수를 정하는 방법도 그 문서에 있습니다.

기본 설치는 헤드리스를 유지합니다. `fastapi`, `uvicorn`은 `studio` extra에만 포함되므로 배치·HPC 사용자가 문서를 실행하기 위해 웹 스택을 받을 필요가 없습니다.

![형상](../../../../../packages/simcase/geometry.png)
![결과](../../../../../packages/simcase/results.png)

- 예제를 읽고, 디스크의 `.json`을 열고, 편집 문서를 다운로드합니다.
- 모델 트리: Domain(형상 `length_unit` 포함), Background, 형상(rect / circle / polygon 추가·순서변경·삭제), 사용자 재료, Physics, Mesh, Study, Results. 노드를 선택하면 편집 폼이 나타나고, 길이는 단위를 붙인 양 문자열(`"1.55 um"`)로 편집합니다. 모든 편집이 형상 보기와 JSON 탭에 즉시 반영되며 검증기의 코드 진단(`W-GEOMETRY-SCALE` 등)이 로그에 표시됩니다.
- 재료: 정확한 이름(`physmat:Si`)으로 쓰고 출처·유효 범위를 갖는 physmat 내장 재료와 문서 상수 재료(exp(−iωt)에서 n과 k ≥ 0). 사용자 Sellmeier 모델은 JSON 탭에 입력합니다. 트리/속성 항목이 모델을 식별하고 계수 편집을 JSON으로 안내합니다.
- 메시 생성: 서버를 통해 meshine으로 생성하고 영역별로 그리며 노드·삼각형 수, 최소각, 평균 품질을 표시합니다.
- 실행(광학 모델): 백그라운드 작업 후 study 지점·모드를 선택하는 모드 장, n_eff 대 매개변수 차트, 파장 sweep 군굴절률 표를 제공합니다. 벡터 결과는 성분 선택과 상대 진폭을 추가하고 추적 sweep은 분지를 식별해 overlap과 군굴절률을 표시합니다. 손실 결과는 Im n_eff(exp(−iωt)에서 양수가 감쇠)와 dB/m 전파 손실을 표시합니다.
- JSON 탭: 문서를 직접 편집하고 적용합니다.
- 열전도: `thermal.steady2d`·`thermal.transient2d` 문서용 전용 화면. 정상 열전도는 결과 메시, 절점 Kelvin, 요소 열유속을 보여 주고, 과도 열전도는 요청 시간 선택과 페이지 단위 열량(H)·이차 범함수(V) 이력을 더합니다. 재료 영역이 있는 문서는 영역 색과 경계, 범례, 영역 표, 커서 아래 영역도 보여 줍니다. [정상](thermal_studio.md)·[과도](thermal_transient_studio.md) Studio 가이드를 참고하세요.

기존 편집기는 빌드 단계와 외부 라이브러리가 없는 단일 HTML 파일(canvas 그리기만 사용)입니다. UI가 커지면 프레임워크를 도입할 수 있습니다. 데스크톱 대신 웹을 사용하므로 어떤 프런트엔드든 같은 문서 형식의 UI를 공유하고 노트북·서버에서 같은 방식으로 실행하며 HTTP로 다른 서비스에 접근할 수 있습니다.

지원하지 않는 기능: 마우스 스케치·Boolean CAD, 3D 뷰어, 기계해석 폼, 메시를 재생성하는 형상 sweep, 사용자 계정, 서버 저장 프로젝트. Studio는 로컬 도구이며 인증된 다중 사용자 서비스가 아닙니다. 신뢰할 수 없는 네트워크에 노출하지 마세요.

### HTTP API

페이지가 사용하며 다른 클라이언트도 사용할 수 있습니다.

| 메서드 | 경로 | 목적 |
|---|---|---|
| GET | `/api/examples`, `/api/examples/{name}` | 예제 문서 |
| GET | `/api/quantities` | 문서가 쓰는 모든 레지스트리 양의 표준 단위와 단위 메뉴(`simcase.quantities`), 길이 단위 |
| GET | `/api/providers` | 설치된 물리 공급자(`simcase.providers.providers()`): 이름·버전·배포판·프로토콜·상태·오류·종류 이름 |
| GET | `/api/materials` | 정확한 `physmat:` 이름의 physmat 내장 재료: 유효 진공 파장(m), 출처 |
| POST | `/api/materials/preview` | 미터 단위 진공 파장 구간에서 `physmat:` 재료의 n, k, `point_count`개 파장에서(2–10,000, 기본 100, 그 밖은 422). 수는 본문 글에서 읽습니다: NaN이나 Infinity는 422 *not readable JSON*, 64자보다 길거나 10의 거듭제곱이 -300–300 밖인 수는 3D 경로처럼 422 *out of range*입니다. 유한하지 않은 글로 쓴 파장(`"inf"`, `"NaN"`, `"1e400"`)은 422 *Input should be a finite number*입니다 |
| POST | `/api/validate` | `{doc}` -> `{ok: true, summary, doc, diagnostics}` 또는 `{ok: false, error, diagnostics}`(헤드리스 종류의 거부도 `physics.<name>.type`의 `E-CONTRACT` 하나를 담음); `doc`는 보낸 그대로의 문서이며 모든 숫자가 쓴 자릿수를 유지 |
| POST | `/api/mesh` | `{doc}` -> `field_units`와 함께 `node_coordinates`(m), `display`, 삼각형·영역·경계 변·통계, `diagnostics` |
| POST | `/api/run` | `{doc}` -> `{job}`; 백그라운드 스레드에서 실행. 물리 종류가 광학 결과를 내지 않는 문서(`simcase.result_types(doc)`에 `RunResult`가 없음)는 작업을 시작하기 전에 400 `{detail, code: "E-CONTRACT", path: "physics.<name>.type"}`을 받고, Studio 3D 실행이 받는 종류는 3D 모델 페이지로 안내합니다 |
| GET | `/api/jobs/{id}` | 상태, 로그 줄, `step`: 광학 작업이 도는 동안 `run(doc, on_event=...)`의 최신 진행 이벤트(`search_started`, [Python에서 사용](#python에서-사용) 참조). 첫 이벤트 전과 작업이 끝나거나 실패한 뒤에는 `null` |
| GET | `/api/jobs/{id}/result` | `effective_index`, `group_index`, `propagation_loss`(summary의 계열), `vacuum_wavelength`, 장, `node_coordinates`(m), 시간, summary |

문서를 받는 모든 route는 요청의 원시 바이트를 `simcase.reader`로 읽습니다. 중복 키, `NaN`, `Infinity`, 형식이 잘못된 JSON, UTF-8이 아닌 텍스트, 짝 없는 서러게이트 이스케이프(`"\ud800"`)가 든 문자열은 코드(`E-KEY-DUPLICATE`, `E-JSON`)와 함께 거부되고(상태 400, 문서 안의 중복 키는 `/api/validate`의 진단), 앞에 붙은 UTF-8 BOM은 받아들이며, 숫자는 쓴 자릿수를 유지하므로 바꾸지 않은 문서는 공백과 문자열 이스케이프 표기(`"\u00b5"`는 `"µ"`로 돌아옴)를 빼고 바이트 그대로 돌아옵니다.

정상·과도 열전도 화면은 별도 capability·검증·실행·결과 route를 씁니다. [정상](thermal_studio.md)·[과도](thermal_transient_studio.md) Studio 가이드를 참고하세요.

`simcase.studio`는 `simcase.__all__`의 이름, 즉 simcase 공개 API만 사용할 수 있으며 그 아래 모듈은 사용할 수 없습니다. 시험이 이를 강제합니다. UI를 엔진 일부가 아닌 소비자로 유지하므로 별도 배포판으로 분리할 때 재작성 대신 이동할 수 있습니다. UI에 엔진이 내보내지 않는 기능이 필요하면 엔진이 의도적으로 공개합니다.

## 자체 검증

```bash
# From the repository root after the development install in the repository README.md
python -m pytest -q tests/simcase
node --test tests/simcase/*.cjs   # Studio JavaScript checks
```

문서는 JSON 왕복 변환을 유지하고, 잘못된 문서는 구체적인 메시지로 거절합니다. Boolean 형상은 영역을 정확히 채웁니다(면적 검사). 손대지 않은 원은 실제 원 위에 노드를 유지합니다. 세 문서를 전체 실행해 참조해와 대조합니다. 220 nm Si 슬랩은 refsol TE0을 1.5e-3까지 재현하고(P1 이산화), 계단형 광섬유는 LP01/LP11 스칼라 모드를 2e-4까지 재현하며, 스칼라 Hadley 리브는 출판 준-TE 값에 5e-4 이내로 접근합니다(남은 차이는 스칼라 근사이며, 벡터 리브는 상대 2e-4 이내와 세분화 시 개선을 확인합니다). sweep에서는 n_eff가 감소하고 n_g > n_eff입니다. 열전도 문서는 아래에 연결한 별도 독립 검증 보고를 갖습니다.

Studio endpoint는 FastAPI test client로 검사하며, n_eff가 슬랩 참조해와 일치하는 전체 실행 작업도 포함합니다. `studio` extra가 없으면 해당 시험은 skip됩니다. CI는 설치된 패키지로 실제 브라우저에서 작은 모델도 실행합니다.

같은 서버의 `/workspace`에서 [실험적 모델 작업공간](workspace.md)을 사용할 수 있습니다. 네이티브 JavaScript 모듈과 별도 지원 범위 계약을 사용하며, 기존 광학·열 편집기도 유지됩니다.

`/fit`의 [매개변수 맞춤 페이지](studio_fit.md)는 `thermal.steady2d` 또는 `mechanics.elasticity2d` 문서의 값을 `simcase.fit`으로 CSV 파일의 행에 맞추고 데이터, 모델, 신뢰대와 잔차를 그립니다.

`/sweep`의 [별도 페이지](studio_sweep.md)는 다중물리 문서를 값 하나를 바꿔 가며 `simcase run`과 똑같이 여러 번 풉니다.

`/geometry-lab`의 실험적 [형상 실험실](geometry_lab.md)은 버전 1 형상 문서의 파라미터를 편집하고 정확 엔진의 영역 복합체를 그립니다. 별도 페이지이며 물리 계산은 하지 않습니다. 그 실험적 [3D 보기](studio_3d.md)는 상자와 슬래브 층으로 된 `3d` 구성 요소를 면 고르기, 면 목록, 단면과 함께 보여 줍니다.

`/uncertainty`의 읽기 전용 [불확도 페이지](uncertainty.md#studio)는 `uncertainty.json`을 열어 통계, 델타 방법의 추정, 입력의 순위를 영어나 한국어로 보여 줍니다. 아무것도 실행하지 않습니다.

## 전체 구성에서의 위치

```
simcase.studio ->  edits the document     (optional simcase[studio] extra)
script / CLI  ->  runs the document      simcase.run
                     |-- meshine   geometry -> mesh
                     |-- physmat   material names -> eps(lambda)
                     |-- galerkin  assembly + eigenproblem
                     '-- refsol    references (tests)
```

## 문서 목록

| 주제 | English | 한국어 |
|---|---|---|
| 패키지 개요 | [Overview](../../../../../packages/simcase/overview.md) | [한국어](overview.md) |
| 물리 공급자 | [Contract](../../../../../packages/simcase/providers.md) | [한국어](providers.md) |
| AI 에이전트용 MCP 서버 | [Guide](../../../../../packages/simcase/mcp_server.md) | [한국어](mcp_server.md) |
| 두 메시 비교 | [Guide](../../../../../packages/simcase/comparing_two_meshes.md) | [한국어](comparing_two_meshes.md) |
| 설계 최적화 | [Guide](../../../../../packages/simcase/optimization.md) | [한국어](optimization.md) |
| 불확도와 민감도 분석 | [Guide](../../../../../packages/simcase/uncertainty.md) | [한국어](uncertainty.md) |
| 측정 데이터에 매개변수 맞춤 | [Guide](../../../../../packages/simcase/fit.md) | [한국어](fit.md) |
| 다중물리 문서 | [Contract](../../../../../packages/simcase/multiphysics_document.md) | [한국어](multiphysics_document.md) |
| 다른 프로그램이 읽는 층 적층과 재료 값 | [Contract](../../../../../packages/simcase/stack.md) | [한국어](stack.md) |
| 다른 전류에서 넓이 없이 닿은 곳 | [Contract](../../../../../packages/simcase/contact_without_area_currents.md) | [한국어](contact_without_area_currents.md) |
| 매개변수 스윕의 한 점 | [Contract](../../../../../packages/simcase/sweep_point.md) | [한국어](sweep_point.md) |
| 도파관 튜토리얼 | [Analyse your own waveguide](../../../../../packages/simcase/waveguide_tutorial.md) | [한국어](waveguide_tutorial.md) |
| 벡터 부분공간 추적 | [Guide](../../../../../packages/simcase/vector_subspace_tracking.md) | [한국어](vector_subspace_tracking.md) |
| 단일 study의 군굴절률 | [Contract](../../../../../packages/simcase/group_index.md) | [한국어](group_index.md) |
| 공진기 문서 | [Contract](../../../../../packages/simcase/cavity3d.md) | [한국어](cavity3d.md) |
| 구동 도파관 문서 | [Contract](../../../../../packages/simcase/em_driven3d.md) | [한국어](em_driven3d.md) |
| 축대칭 전자기 문서 | [Contract](../../../../../packages/simcase/em_axisymmetric.md) | [한국어](em_axisymmetric.md) |
| 3D 유도 가열 문서 | [Contract](../../../../../packages/simcase/em_induction_heating3d.md) | [한국어](em_induction_heating3d.md) |
| 3D 정자기·와전류 문서 | [Contract](../../../../../packages/simcase/em_magnetic3d.md) | [한국어](em_magnetic3d.md) |
| 3D 과도 와전류 문서 | [Contract](../../../../../packages/simcase/em_transient_eddy3d.md) | [한국어](em_transient_eddy3d.md) |
| 3D 정상 상태 움직이는 도체 문서 | [Contract](../../../../../packages/simcase/em_moving_conductor3d.md) | [한국어](em_moving_conductor3d.md) |
| 다공성 매질 문서 | [Contract](../../../../../packages/simcase/porous2d.md) | [한국어](porous2d.md) |
| 열전 문서 | [Contract](../../../../../packages/simcase/thermoelectric3d.md) | [한국어](thermoelectric3d.md) |
| 변포화 유동 문서(Richards) | [Contract](../../../../../packages/simcase/richards2d.md) | [한국어](richards2d.md) |
| 열·탄성 문서의 메시 검사 | [Contract](../../../../../packages/simcase/mesh_check.md) | [한국어](mesh_check.md) |
| 판·쉘 문서 | [Contract](../../../../../packages/simcase/mechanics_shell.md) | [한국어](mechanics_shell.md) |
| 적층·파손 문서 | [Contract](../../../../../packages/simcase/mechanics_laminate.md) | [한국어](mechanics_laminate.md) |
| 판·쉘 진동수·좌굴 문서 | [Contract](../../../../../packages/simcase/mechanics_shell_modes.md) | [한국어](mechanics_shell_modes.md) |
| 골조 문서 | [Contract](../../../../../packages/simcase/frame3d.md) | [한국어](frame3d.md) |
| 공개된 문제를 문서로 풀기 | [Comparison](../../../../../packages/simcase/verification_documents.md) | [한국어](verification_documents.md) |
| 추적 문서 | [Contract](../../../../../packages/simcase/tracing3d.md) | [한국어](tracing3d.md) |
| 대변위 골조 문서 | [Contract](../../../../../packages/simcase/frame_large_displacement3d.md) | [한국어](frame_large_displacement3d.md) |
| 큰 처짐의 쉘 문서 | [Contract](../../../../../packages/simcase/shell_large_displacement3d.md) | [한국어](shell_large_displacement3d.md) |
| 예제의 값이 얼마나 정확한가, 메시에 따라 커지는 값 | [Comparison](../../../../../packages/simcase/example_accuracy.md) | [한국어](example_accuracy.md) |
| 답이 공개된 연결 문제: 전류, 열, 유동, 응력 | [Comparison](../../../../../packages/simcase/coupled_problems.md) | [한국어](coupled_problems.md) |
| 공개된 문제: 열, 유동, 지반, 화학종, 접촉, 충돌, 전자기장, 소자, 골조 | [Comparison](../../../../../packages/simcase/published_problems.md) | [한국어](published_problems.md) |
| 정상 열전도 문서 | [Contract](../../../../../packages/simcase/thermal_steady2d.md) | [한국어](thermal_steady2d.md) |
| 정상 열전도 검증 | [Report](../../../../../packages/simcase/thermal_simcase_independent_validation.md) | [한국어](thermal_simcase_independent_validation.md) |
| 정상 경계조건 | [Contract](../../../../../packages/simcase/thermal_steady_boundary2d.md) | [한국어](thermal_steady_boundary2d.md) |
| 열전도 영역 문서 | [Contract](../../../../../packages/simcase/thermal_regions2d.md) | [한국어](thermal_regions2d.md) |
| 정상 경계조건 검증 | [Report](../../../../../packages/simcase/steady_boundary_independent_validation.md) | [한국어](steady_boundary_independent_validation.md) |
| 과도 열전도 문서 | [Contract](../../../../../packages/simcase/thermal_transient2d.md) | [한국어](thermal_transient2d.md) |
| 상변화 문서 | [Contract](../../../../../packages/simcase/thermal_phase_change2d.md) | [한국어](thermal_phase_change2d.md) |
| 3D 상변화 문서 | [Contract](../../../../../packages/simcase/thermal_phase_change3d.md) | [한국어](thermal_phase_change3d.md) |
| 화학종 수송 문서 | [Contract](../../../../../packages/simcase/species_transport2d.md) | [한국어](species_transport2d.md) |
| 얇은 막 문서 | [Contract](../../../../../packages/simcase/thin_film2d.md) | [한국어](thin_film2d.md) |
| 압축성 유동 문서 | [Contract](../../../../../packages/simcase/compressible_flow2d.md) | [한국어](compressible_flow2d.md) |
| 매질 속 전도와 복사 | [Contract](../../../../../packages/simcase/participating_radiation2d.md) | [한국어](participating_radiation2d.md) |
| 열점성 음향 문서 | [Contract](../../../../../packages/simcase/acoustics_thermoviscous2d.md) | [한국어](acoustics_thermoviscous2d.md) |
| 음향 문서의 다공성 흡음재 | [Contract](../../../../../packages/simcase/acoustics_porous_regions.md) | [한국어](acoustics_porous_regions.md) |
| 음향 문서의 타공판 | [Contract](../../../../../packages/simcase/acoustics_perforated_plates.md) | [한국어](acoustics_perforated_plates.md) |
| 음향 문서의 얇은 스크린 | [Contract](../../../../../packages/simcase/acoustic_screens.md) | [한국어](acoustic_screens.md) |
| 1/3 옥타브 대역의 음향 결과 | [Contract](../../../../../packages/simcase/acoustic_bands.md) | [한국어](acoustic_bands.md) |
| 정상 열전도 Studio | [Guide](../../../../../packages/simcase/thermal_studio.md) | [한국어](thermal_studio.md) |
| 정상 Studio 검증 | [Report](../../../../../packages/simcase/studio_thermal_independent_validation.md) | [한국어](studio_thermal_independent_validation.md) |
| 과도 열전도 Studio | [Guide](../../../../../packages/simcase/thermal_transient_studio.md) | [한국어](thermal_transient_studio.md) |
| 과도 Studio 검증 | [Report](../../../../../packages/simcase/studio_transient_thermal_independent_validation.md) | [한국어](studio_transient_thermal_independent_validation.md) |

## 라이선스

Apache License 2.0 — [LICENSE](../../../../../../packages/simcase/LICENSE), [NOTICE](../../../../../../packages/simcase/NOTICE)를 참조하세요.

Copyright 2026 Yongha Kim (FieldAlgo)
