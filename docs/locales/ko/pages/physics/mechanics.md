# 역학·열탄성 연계

[English](../../../../physics/mechanics.md) | **한국어**

[문서 홈](../index.md)

평면 응력·평면 변형률을 고르고 변위 구속과 하중을 정의합니다. 처방 온도 역학, 정상 열→역학, 선택한 과도 열 시간의 역학은 같은 메시를 사용하는 서로 다른 명시적 흐름입니다.

## 첫 Python 해석 튜토리얼

- [튜토리얼: STEP 파일에서 브래킷의 응력까지](../packages/galerkin/step_stress_tutorial.md)
- [첫 3D 응력 문서: 하중을 받는 강철 팔](../packages/simcase/mechanics_elasticity3d_tutorial.md)
- [첫 3D 열응력 문서: 두 금속을 붙인 띠](../packages/simcase/mechanics_thermoelastic3d_tutorial.md)
- [첫 수분 문서: 습한 공기 속의 구리 위 플라스틱](../packages/simcase/moisture3d_tutorial.md)
- [첫 3D 진동 문서: 강철 팔의 울림](../packages/simcase/mechanics_modes3d_tutorial.md)
- [튜토리얼: 셀 하나의 유효 물성과 층판 이론 비교](../packages/galerkin/unit_cell_tutorial.md)
- [3D 하중과 변위 구속](../packages/galerkin/elasticity3d.md)
- [구속된 고체의 고유진동수와 모드 형상](../packages/galerkin/structural_modes3d.md)
- [축소한 부품을 이은 조립체의 고유진동(Craig–Bampton)](../packages/galerkin/substructuring3d.md)
- [순환 대칭: 한 조각으로 푸는 바퀴](../packages/galerkin/cyclic_symmetry3d.md)
- [부분 모델: 거친 모델의 한 부분을 곱게 풀기](../packages/galerkin/submodel3d.md)
- [진동하는 부품의 상태 공간 모델과 결합](../packages/galerkin/structural_state_space3d.md)
- [문서로 만드는 상태 공간 모델(`mechanics.state_space3d`)](../packages/simcase/state_space3d.md)
- [정적 하중을 받는 고체의 고유진동수](../packages/galerkin/prestressed_modes3d.md)
- [정적 하중을 받는 고체의 조화 응답](../packages/galerkin/prestressed_harmonic3d.md)
- [회전하는 고체의 모드, 캠벨 선도, 임계 속도](../packages/galerkin/rotating_modes3d.md)
- [볼트 예하중, 강체 연결과 하중 분배, 점 스프링](../packages/galerkin/structural_connections3d.md)
- [조화 하중에 대한 변위·응력의 크기와 위상](../packages/galerkin/structural_harmonic3d.md)
- [랜덤 기저 가속도에 대한 응답 PSD와 RMS](../packages/galerkin/random_vibration3d.md)
- [지진·충격 설계 스펙트럼에 대한 최대 응답(SRSS, CQC)](../packages/galerkin/response_spectrum3d.md)
- [전류가 흐르는 도체의 3D 열응력 계산](../packages/galerkin/electrothermomechanical_3d.md)
- [3D 히터를 켜고 끌 때의 열응력 추적](../packages/galerkin/transient_heater_3d.md)
- [응력 이력의 피로 수명: rainflow 세기와 Miner 손상](../packages/galerkin/fatigue.md)
- [3D 균열 앞면을 따른 응력 확대 계수](../packages/galerkin/fracture3d.md)
- [Paris 법칙으로 구하는 피로 균열 진전 수명](../packages/galerkin/crack_growth.md)

- [첫 열탄성 해석: 열전도에서 역학으로](../packages/galerkin/thermoelastic_tutorial.md)
- [첫 배치 최적화: 단단한 외팔보](../packages/galerkin/topology_optimization_tutorial.md)
- [첫 접촉 해석: 블록을 누르는 롤러](../packages/galerkin/contact2d_tutorial.md)
- [첫 대변형 해석: 크게 휘는 무른 띠](../packages/galerkin/hyperelasticity3d_tutorial.md)
- [첫 하중 진동 해석: 음이 바뀌는 띠](../packages/galerkin/prestressed_modes3d_tutorial.md)
- [첫 회전체 진동 해석: 날개는 언제 공진할까?](../packages/galerkin/rotating_modes3d_tutorial.md)

## 실행 경로와 한계

균질 직사각형 하나나 이름 있는 재료 영역의 정적 선형탄성과, 같은 메시의 정상 열전도 후 열응력은 JSON/CLI로도 headless 실행합니다([선형탄성·열탄성 문서](../packages/simcase/mechanics2d.md), 모든 값이 단위를 함께 쓰는 형식 0.3: 평면응력·평면변형률, 처방 변위 성분, 직교좌표계 traction, 이름 있는 영역 경계의 계기압, 상수 체적력, 변이나 경계별 열 데이터). 처방 온도와 2D 과도 열→역학은 Python 전용입니다. Studio는 [3D 모델](../packages/simcase/studio_3d.md#구조와-고유진동수)에서 대부분의 3D 구조 문서 종류를 만들어 실행하며, 2D 탄성 양식은 없습니다. 이 2D 문서는 선형 소변형률 역학이고 열→역학은 열로 되먹임 없는 단방향입니다. 정상 연계 흐름이 별도 flux/Robin/traction 확장을 자동으로 지원하지는 않습니다. 과도 열 snapshot의 역학은 준정적이며 구조 동역학이 아닙니다.

## JSON/CLI 문서

- [선형탄성·열탄성 문서](../packages/simcase/mechanics2d.md)
- [지지된 3D 구성 요소의 고유진동수(`mechanics.modes3d`)](../packages/simcase/mechanics_modes3d.md):
  `3d` 구성 요소 하나, 재료별 E·ν·밀도, fixed·roller 지지, 가장 낮은 모드
- [설계 스펙트럼에 대한 3D 구성 요소의 최대 응답(`mechanics.response_spectrum3d`)](../packages/simcase/mechanics_response_spectrum3d.md):
  밑면이 흔들리는 `3d` 구성 요소 하나, 가장 낮은 모드들을 SRSS나 CQC로 합침
- [랜덤 기저 진동에 대한 3D 구성 요소의 RMS 응답(`mechanics.random_vibration3d`)](../packages/simcase/mechanics_random_vibration3d.md):
  밑면이 흔들리는 `3d` 구성 요소 하나, 단측 가속도 밀도, 이름을 준 절점의 응답 밀도
- [정적 하중을 받는 3D 구성 요소의 고유진동수(`mechanics.prestressed_modes3d`)](../packages/simcase/mechanics_prestressed_modes3d.md):
  견인력, 압력, 체적력이나 열응력, 4절점·10절점 사면체
- [메시 파일을 문서의 기하로 쓰기(`geometry.mesh_file`)](../packages/simcase/mesh_file.md):
  Gmsh, Abaqus, Nastran, Exodus 메시로 푸는 정적 응력, 고유진동수, 바퀴
- [한 조각으로 푸는 바퀴의 고유진동수(`mechanics.cyclic_modes3d`)](../packages/simcase/mechanics_cyclic3d.md):
  멈추거나 돌거나 뜨거운 날개 달린 원판, 조화 지수별
- [한 조각으로 푸는 바퀴의 정적 응력(`mechanics.cyclic_elasticity3d`)](../packages/simcase/mechanics_cyclic3d.md#static-loads):
  스스로 도는 힘과 조각마다 다른 하중
- [정적 하중을 받는 3D 구성 요소의 조화 응답(`mechanics.prestressed_harmonic3d`)](../packages/simcase/mechanics_prestressed_harmonic3d.md):
  응력을 주는 변하지 않는 하중과 물체를 흔드는 조화 하중, Rayleigh 감쇠
- [도는 3D 구성 요소의 진동(`mechanics.rotating_modes3d`)](../packages/simcase/mechanics_rotating_modes3d.md):
  캠벨 선도, 두 좌표계의 선회, 안정성, 임계 회전수
- [지지된 3D 구성 요소의 선형 좌굴(`mechanics.buckling3d`)](../packages/simcase/mechanics_buckling3d.md):
  `3d` 구성 요소 하나, 재료별 E·ν, fixed·roller 지지, 하중의 가장 낮은 양의 하중 배수
- [3D 구성 요소의 위상 최적화(`mechanics.topology3d`)](../packages/simcase/mechanics_topology3d.md):
  `3d` 구성 요소 하나의 고체 재료 하나, 고정 지지, 부피 분율에서 가장 단단한 배치
- [2D 구성 요소의 위상 최적화(`mechanics.topology2d`)](../packages/simcase/mechanics_topology2d.md):
  `2d` 구성 요소 하나의 고체 재료 하나, 평면 응력 또는 변형률, 성분별 지지, 부피 분율에서 가장 단단한 배치
- [2D 계면의 박리(`mechanics.cohesive2d`)](../packages/simcase/mechanics_cohesive2d.md):
  `2d` 구성 요소 하나의 두 영역 사이 혼합 모드 응집 법칙, 초기 균열, 제어 변위 경로
- [3D 계면의 박리(`mechanics.cohesive3d`)](../packages/simcase/mechanics_cohesive3d.md):
  `3d` 구성 요소 하나의 두 층 사이 같은 법칙, 영역으로 그리는 균열, 폭을 나눈 띠의 앞면
- [상자 안 균열의 응력 확대 계수(`mechanics.crack3d`)](../packages/simcase/mechanics_crack3d.md):
  상자 안의 표면, 묻힌, 폭 전체 균열. 메시는 실행이 만듭니다
- [상자 안 균열의 피로 수명(`results.crack_growth`)](../packages/simcase/crack_life.md):
  폭 전체, 원형, 표면 균열의 여러 크기에서 푼 K에 Paris 법칙을 적분
- [주기 단위 셀의 유효 물성(`mechanics.homogenization2d`, `mechanics.homogenization3d`, `thermal.homogenization2d`, `thermal.homogenization3d`)](../packages/simcase/homogenization.md):
  재료 영역의 `2d`·`3d` 셀 하나의 유효 강성 또는 열전도도, 전체 셀 또는 거울 복사한 1/4·1/8 셀
- [지지된 3D 구성 요소의 조화 응답(`mechanics.harmonic3d`)](../packages/simcase/mechanics_harmonic3d.md):
  `3d` 구성 요소 하나, 재료별 E·ν·밀도, fixed·roller 지지, 주어진 주파수의 같은 위상 하중, Rayleigh 감쇠
- [3D 구성 요소의 음향–구조 연성 응답(`mechanics.vibroacoustic3d`)](../packages/simcase/mechanics_vibroacoustic3d.md):
  고체와 유체 영역으로 된 `3d` 구성 요소 하나, 고체에 지지·하중, 유체에 음향 조건, 주어진 주파수의 같은 위상 구동
- [무한 유체 속에서 진동하는 고체와 그 소리(`mechanics.vibroacoustic_exterior3d`)](../packages/simcase/mechanics_vibroacoustic_exterior3d.md):
  공기나 물속의 고체 `3d` 구성 요소 하나, 하중이나 입사파, 방사 파워와 유체 안 점의 음압
- [벽의 점성·열 손실이 있는 소리(`acoustics.thermoviscous2d`)](../packages/simcase/acoustics_thermoviscous2d.md):
  `2d`나 `axisymmetric` 구성 요소의 기체 한 가지, 주어진 주파수의 구동과 임피던스, 손실과 투과
- [3D 유체의 음압과 음향 모드(`acoustics.pressure3d`, `acoustics.modes3d`)](../packages/simcase/acoustics3d.md):
  유체 영역으로 된 `3d` 구성 요소 하나, 경계별 압력·법선 속도·임피던스, 주어진 주파수의 구동 응답 또는 공동 모드
- [지지된 3D 구성 요소의 과도 응답(`mechanics.transient3d`)](../packages/simcase/mechanics_transient3d.md):
  `3d` 구성 요소 하나, 재료별 E·ν·밀도, fixed·roller 지지, 정지에서의 계단 하중, Rayleigh 감쇠
- [문서의 응력 이력에서 구하는 피로 수명(`results.fatigue`)](../packages/simcase/fatigue_life.md):
  3D 과도 문서가 저장한 열 사이클이나 진동에 대한 rainflow 계수와 Miner 합
- [지지된 3D 구성 요소의 정적 압전(`piezoelectric.static3d`)](../packages/simcase/piezoelectric_static3d.md):
  `3d` 구성 요소 하나, 재료별 전체 압전 텐서, fixed·roller 지지, 전압 전극과 부유 전극
- [압전 3D 구성 요소의 공진·반공진(`piezoelectric.modes3d`)](../packages/simcase/piezoelectric_modes3d.md):
  단자 전극 단락·개방, MAC로 확인한 짝, 짝마다 유효 결합, 무손실
- [압전 3D 구성 요소의 조화 응답과 어드미턴스(`piezoelectric.harmonic3d`)](../packages/simcase/piezoelectric_harmonic3d.md):
  주파수 목록에서 무손실이거나 재료 손실이 있는 응답, 구동 전극의 어드미턴스·임피던스
- [3D 구성 요소의 하중 아래 정적 응력(`mechanics.elasticity3d`)](../packages/simcase/mechanics_elasticity3d.md):
  `3d` 구성 요소 하나, 재료별 E·ν, fixed·roller 지지, 견인력, 게이지 압력, 체적력
- [3D 구성 요소의 볼트, 이음, 링크, 스프링](../packages/simcase/mechanics_connections3d.md):
  볼트 예하중과 하중을 받을 때의 변화, 이음이 벌어질 곳의 경고, 강체·분배 링크, 스프링, 점 질량
- [하중 경로를 따른 3D 구성 요소의 J2 소성(`mechanics.plasticity3d`)](../packages/simcase/mechanics_plasticity3d.md):
  `3d` 구성 요소 하나, 재료별 E·ν·항복 응력·선형 경화, 지지와 지정 변위, 부하·제하·반전
- [3D 구성 요소의 대변형 J2 소성(`mechanics.finite_strain_plasticity3d`)](../packages/simcase/mechanics_finite_plasticity3d.md):
  `3d` 구성 요소 하나, 로그 탄성 변형률의 F = Fe Fp, 재료별 E·ν·항복 응력·선형 등방 경화, 사하중 공칭 견인력, 평균 팽창 10절점 사면체, 곡면 구형 공동, 멈춘 경로는 부분 결과로 보존
- [3D 금속 부품의 반복 소성(Chaboche)](../packages/galerkin/chaboche_plasticity3d.md):
  하중 경로를 따른 이력 곡선, 반복 경화·연화, 라체팅, 소변형
- [흙·암석·콘크리트의 3D 소성(Drucker–Prager)](../packages/galerkin/drucker_prager3d.md):
  Mohr–Coulomb 상수, 별도의 팽창각, 점착력 경화, 하중 경로, 소변형
- [초탄성 3D 구성 요소의 대변형(`mechanics.hyperelasticity3d`)](../packages/simcase/mechanics_hyperelasticity3d.md):
  `3d` 구성 요소 하나, Neo-Hookean·Mooney–Rivlin·Ogden, 재료별 E·ν, 지지와 지정 변위, 사하중 공칭 견인력과 체적력, 하중 걸음
- [3D 몸체의 접촉, 마찰 없음 또는 Coulomb 마찰(`mechanics.contact3d`)](../packages/simcase/mechanics_contact3d.md):
  `3d` 구성 요소 하나의 분리된 몸체들, 또는 몸체와 강체 평면·구, 재료별 E·ν, 미소 변형, 하중 경로를 따른 Coulomb 마찰
- [평면 몸체의 접촉, 작은 미끄러짐 또는 대미끄러짐(`mechanics.contact2d`)](../packages/simcase/mechanics_contact2d.md):
  `2d` 구성 요소 하나의 분리된 몸체들, 또는 몸체와 강체 직선·원기둥, 재료별 E·ν, 평면 응력·변형률, 작은 미끄러짐 또는 대미끄러짐, 하중 계수와 강체 평행 이동의 하중 경로를 따른 Coulomb 마찰
- [3D 구성 요소의 정상 열 후 열응력(`mechanics.thermoelastic3d`)](../packages/simcase/mechanics_thermoelastic3d.md):
  `3d` 구성 요소 하나, 재료별 E·ν·α, fixed·roller 지지, 아직 하중 없음
- [직사각형 문서의 판과 쉘(`mechanics.plate2d`, `mechanics.shell3d`)](../packages/simcase/mechanics_shell.md):
  등방 Mindlin 판과 적층판, 평면·원통·구면의 등방·적층 쉘
- [판과 쉘의 이름 붙인 적층, 층 강도, 파손](../packages/simcase/mechanics_laminate.md):
  다섯 기준의 파손 여유 배수, 쉘의 층 강성 저감 스터디
- [판과 쉘의 고유진동수와 좌굴(`mechanics.plate_modes2d`, `mechanics.plate_buckling2d`, `mechanics.shell_modes3d`, `mechanics.shell_buckling3d`)](../packages/simcase/mechanics_shell_modes.md):
  가장 낮은 진동수, 또는 완전한 형상이 하중의 몇 배에서 좌굴하는지
- [2D 다공성 매질(`flow.darcy2d`, `flow.darcy_transient2d`, `mechanics.poroelasticity2d`)](../packages/simcase/porous2d.md):
  직사각형 또는 2d 구성 요소에서 정상·과도 다르시 유동과 준정적 Biot 압밀, 시간 표
- [2D 구성 요소의 상장 취성 파괴(`mechanics.phase_field_fracture2d`)](../packages/simcase/mechanics_phase_field_fracture2d.md):
  `2d` 구성 요소 하나, AT1 또는 AT2, 인장–압축 분할, 기본값 없는 길이 척도와 Gc, 곧은 초기 균열, 하중 경로; 단계마다 손상·반력·에너지
- [실험 단계: 부서질 때까지 당긴 적층판(`mechanics.laminate_damage2d`)](../packages/simcase/mechanics_laminate_damage2d.md)
- [3D 구성 요소의 상장 취성 파괴(`mechanics.phase_field_fracture3d`)](../packages/simcase/mechanics_phase_field_fracture3d.md):
  `3d` 구성 요소 하나, AT1 또는 AT2, 인장–압축 분할, 기본값 없는 길이 척도와 Gc, 평면 다각형 초기 균열, 하중 경로; 풀이 전에 저장 크기와 실행 비용 추정; 단계마다 손상·반력·에너지
- [3D 골조(`mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d`)](../packages/simcase/frame3d.md):
  JSON으로 쓴 이름 붙은 절점·부재의 골조: 정적, 고유진동수, 선형 좌굴
- [대변위 3D 골조(`mechanics.frame_large_displacement3d`)](../packages/simcase/frame_large_displacement3d.md):
  같은 골조가 큰 변위와 회전에서 따라가는 정적 경로, 하중 제어나 호장법; 극한점, 분기점, 멈춘 경로
- [큰 처짐의 쉘, 좌굴을 지나서(`mechanics.shell_large_displacement3d`)](../packages/simcase/shell_large_displacement3d.md):
  하중이 커지는 동안 좌굴과 뛰어넘기를 지나 쉘을 따라가는 문서

## Python 계약과 수식

- [판과 쉘의 고유진동수](../packages/galerkin/plate_shell_modes.md)
- [판과 쉘의 선형 좌굴](../packages/galerkin/plate_shell_buckling.md)
- [큰 처짐의 쉘, 좌굴을 지나서](../packages/galerkin/shell_path.md)
- [2차원 소변형률 탄성](../packages/galerkin/elasticity2d.md)
- [2D 탄성의 직교좌표계 경계 traction](../packages/galerkin/elasticity_traction.md)
- [처방 온도장 열탄성: 2D 기계 단계](../packages/galerkin/prescribed_temperature_thermoelasticity.md)
- [처방 온도 열탄성과 전체 기계 traction](../packages/galerkin/thermoelastic_traction.md)
- [명시적인 정상 열전도 → 열탄성 기계단계](../packages/galerkin/thermal_mechanical_workflow.md)
- [과도 열전도에서 준정적 역학으로](../packages/galerkin/transient_thermal_mechanical.md)
- [이름 있는 영역별 구간 상수 재료](../packages/galerkin/multimaterial.md)
- [2D 정상 Stokes(크리핑) 유동](../packages/galerkin/stokes.md); 문서로는 [2D 유동 문서(`flow.stokes2d`)](../packages/simcase/flow2d.md)
- [토양의 2D 변포화 유동(Richards 방정식)](../packages/galerkin/richards.md)(van Genuchten·Gardner 토양, 침출면; 문서로는 [`flow.richards2d`](../packages/simcase/richards2d.md))
- [토양의 3D 변포화 유동(Richards 방정식)](../packages/galerkin/richards3d.md)(2D 엔진의 토양과 규칙을 사면체 위에서, 총량; 대기 경계는 아직 없음)
- [2D 정상 Navier–Stokes 유동](../packages/galerkin/navier_stokes.md); 문서로는 [`flow.navier_stokes2d`](../packages/simcase/flow2d.md#navierstokesflownavier_stokes2d)
- [Spalart–Allmaras 모델의 2D RANS](../packages/galerkin/rans.md)(실험적: 난류 평판은 수렴하지만 c_f가 아직 등록한 2 % 안으로 격자 수렴하지 않음)
- [Menter k-ω SST 모델의 2D RANS](../packages/galerkin/rans_sst.md)(실험적)
- [2D 정상 자연 대류(Boussinesq)](../packages/galerkin/buoyant_flow.md)(층류; 유체·고체 영역에서 유동과 열을 함께 풂)
- [2D 과도 자연 대류(Boussinesq)](../packages/galerkin/transient_buoyant_flow.md)(층류; 시간은 BDF2, BDF2를 이어 가는 재시작)
- [3D 정상 자연 대류(Boussinesq)](../packages/galerkin/buoyant_flow3d.md)(층류; 사면체의 유체·고체 영역에서 유동과 열을 함께 풂)
- [정상 2D 유체–구조 연성](../packages/galerkin/fsi.md)(층류 속 St. Venant–Kirchhoff 고체; 정상만)
- [2D 정전 구동과 풀인](../packages/galerkin/electrostatic_actuation.md)
- [정상 3D 유체–구조 연성](../packages/galerkin/fsi3d.md)(층류 속 초탄성 고체; 정상만)
- [비정상 3D 유체–구조 연성](../packages/galerkin/fsi3d_transient.md)(움직이는 격자의 층류 속 동적 St. Venant–Kirchhoff 고체)
- [초기응력이 있는 3D 정전 구동, 풀인, 고유진동수](../packages/galerkin/electrostatic_actuation3d.md)
- [3D 정상 Stokes 유동](../packages/galerkin/stokes3d.md); 문서로는 [3D 유동 문서(`flow.stokes3d`)](../packages/simcase/flow3d.md)
- [3D 정상 Navier–Stokes 유동](../packages/galerkin/navier_stokes3d.md); 문서로는 [`flow.navier_stokes3d`](../packages/simcase/flow3d.md#navierstokesflownavier_stokes3d)
- 문서로 푸는 2D·3D 과도 Navier–Stokes 유동: [과도 유동 문서(`flow.transient_navier_stokes2d`, `flow.transient_navier_stokes3d`)](../packages/simcase/transient_flow.md)
- 문서로 푸는 2D 정상·과도 유체-구조 상호작용: [유체-구조 문서(`fsi.steady2d`, `fsi.transient2d`)](../packages/simcase/fsi2d.md)
- 문서로 푸는 자기장 속 액체금속 유동: [액체금속 문서(`flow.mhd_duct2d`, `flow.mhd2d`)](../packages/simcase/mhd2d.md)
- 문서로 푸는, 자석의 끝을 지나는 3D 액체금속 유동: [3D 액체금속 관로(`flow.mhd3d`)](../packages/simcase/mhd3d.md)
- 문서로 푸는 액체금속 관로의 온도: [액체금속 관로의 열(`thermal.mhd_duct2d`)](../packages/simcase/mhd_duct_heat2d.md)
- 문서로 푸는 볼과 롤러 접촉의 유막: [윤활 접촉 문서(`mechanics.elastohydrodynamic_contact`)](../packages/simcase/elastohydrodynamic_contact.md)
- [3D 과도 Navier–Stokes 유동](../packages/galerkin/transient_navier_stokes3d.md)
- [2D 평면 변형률 압전](../packages/galerkin/piezoelectric.md)
- [3D 압전](../packages/galerkin/piezoelectric3d.md)
- [2D 과도 Navier–Stokes 유동](../packages/galerkin/transient_navier_stokes.md)
- [움직이는 격자 위의 2D 유동과 고체 동역학](../packages/galerkin/ale_navier_stokes.md)(임의 라그랑주–오일러 유동, St. Venant–Kirchhoff 동역학)
- [주어진 유동에 실려 가는 작은 입자](../packages/galerkin/particle_tracing.md); 문서로: [3D 입자·광선 추적 문서(`flow.particles3d`)](../packages/simcase/tracing3d.md)


## 검증 기록

- [2D 탄성의 독립 수용 검증](../packages/galerkin/elasticity2d_independent_validation.md)
- [경계 traction의 독립 수용 검증](../packages/galerkin/elasticity_traction_independent_validation.md)
- [처방 온도장 기계단계의 독립 수용 검증](../packages/galerkin/prescribed_temperature_thermoelasticity_independent_validation.md)
- [처방 온도 열탄성 traction 독립 수용](../packages/galerkin/thermoelastic_traction_independent_validation.md)
- [정상 열전도 → 기계 workflow 독립 수용](../packages/galerkin/thermal_mechanical_independent_validation.md)
- [검증 문제 모음: 직접 돌려 보는 공개 문제, 분야별](../packages/galerkin/verification_collection.md)
- [공개 기준값 벤치마크: 바이메탈 띠, NAFEMS T4·LE1·LE10, Schäfer–Turek 2D-1, 측정 휨](../packages/galerkin/public_benchmarks.md)


[모델 구성](../modeling/index.md) · [결과와 신뢰성](../results/index.md) · [전체 물리 문제](index.md)
