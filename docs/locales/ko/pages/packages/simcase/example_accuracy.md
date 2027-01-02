# 예제의 값이 얼마나 정확한가

[English](../../../../../packages/simcase/example_accuracy.md) | **한국어**

[문서 홈](../../index.md) · [문서 유형별 예제](overview.md)

[`examples/simcase`](../../../../../../examples/simcase)의 문서는 빨리 풀리도록 고른 메시로 돕니다. 2027-01-02에 요소를 절반(3D는 3분의 2)으로 줄이고, 시간 간격을
반으로 줄이고, 2차 요소를 쓸 수 있는 유형은 2차 요소로도 다시 풀어, 실행이 화면에 쓰는 값과 가장 크고 작은 값을 견주었습니다. **대부분의 예제는 5 % 안에서
맞습니다.** 이 쪽은 더 벗어난 것으로 찾은 값을 적습니다. 값에 끝이 없거나, 맞는 메시가 시간을 두 배 넘게 쓰는 것들입니다.

이 찾기에는 한계가 있습니다. 삼각형 가운데에서 읽는 응력처럼 요소 크기에 비례해서만 가까워지는 값은, 아직 8 % 틀릴 때에도 4 %만 움직입니다. 그런 값은 셋째 메시로도
풀었습니다. 결과 파일의 장은 견주지 않았고, 화면과 요약에 나오는 값만 보았습니다. 이를테면 `transient_plate`와 `harmonic_plate`의 파일에 있는 최대 응력은 붙잡은 변에서
1.5배로 커집니다. 여기 없는 값도 틀릴 수 있으니, 어떤 값에 기대기 전에 두 메시로 푸십시오.

다음은 고운 모델의 메모리나 시간이 시험한 기계(15 GB, 25분)를 넘어 풀지 않았습니다:
`moving_conductor3d_falling_magnet`, `moving_conductor3d_rotating_sphere`, `moving_conductor3d_plate_under_coil`, `published_taylor_cylinder`,
`published_square_cylinder_shedding`, `verification_peeled_beam`. 더 고운 요소가 그 유형의 크기 한도를 넘는 것: `sliding_cylinder_on_block`,
`published_pressed_cylinders`, `published_roller_on_block`. `published_*`와 `verification_*`는 발표된 값과 견주어 두었습니다: [열에서 골조까지](published_problems.md), [나머지 문서](verification_documents.md).

## 메시를 줄일수록 커지는 값

날카로운 모서리나 꼭짓점, 붙잡은 면의 둘레에서는 참값에 끝이 없습니다. 요약의 최대값은 그때 마지막 요소의 값이라, 부품이 얼마나 튼튼한지가 아니라 요소가 얼마나
작은지를 말합니다. 마지막 칸의 값을 대신 읽으십시오.

| 예제 | 값 | 예제의 메시, 그다음 더 고운 메시 | 대신 읽을 값 |
|---|---|---|---|
| `flow_lid_cavity` | 최대 압력 | 43, 81, 156 Pa | 덮개 양 끝에서 떨어진 곳의 압력, 유동 |
| `flow_channel_post`, `flow_pipe_axisymmetric`, `flow_pipe_pressure_loss` | 최대 압력 | 60, 75, 126; 6.3, 9.0; 10.2, 10.8 Pa | 유량, 기둥이 받는 힘, 압력 손실 |
| `flow_duct_stokes3d`, `flow_duct_navier_stokes3d`(`_gmres`도) | 최대 압력 | 0.25, 0.42; 3.1, 4.9 Pa | 두 끝 사이의 `pressure_loss` |
| `mhd_channel_brake2d`, `species_channel_stokes_reactor`, `tracing_settling_duct` | 최대 압력 | 0.22, 0.37; 0.086, 0.107, 0.182; 0.38, 0.73 Pa | 압력 손실; 농도; 경로와 도착 |
| `transient_channel_startup`, `transient_duct_startup3d`, `published_duct_startup` | 최대 또는 최소 압력 | 0.90, 1.28, 1.69; 1.2, 2.1; −0.26, −0.30 Pa | 속도, 유량, 벽의 마찰력 |
| `em_electrostatics_board_trace`, `published_microstrip` | 배선 꼭짓점의 최대 전기장 | 5.6, 8.7, 12.0 kV/m; 0.98, 1.49, 2.00 kV/m | 전하(정전 용량), 에너지 |
| `elastic_arm3d` | 붙잡은 끝의 최대 응력 | 51, 63 MPa | 처짐, 길이 절반의 응력 |
| `circuit_board_cooling` | 기판과 프로세서의 최대 응력 | 12.4, 14.2, 15.9; 35.8, 41.1, 45.0 MPa | 온도, 휨, 가장자리에서 떨어진 곳의 응력 |
| `coupled_heated_tube` | 붙잡은 끝의 최대 응력 | 41, 49, 52 MPa | 끝에서 떨어진 곳의 응력, [맞춤으로 읽은 값](coupled_problems.md) |
| `cyclic_fan_blade_force` | 날개 뿌리의 최대 응력 | 30, 42, 43, 52 MPa | 변위(아래), 날개 중간의 응력 |
| `bolted_plates` | 최대 응력; 이음의 최대 수직 응력 | 726, 819, 789 MPa; 머리 밑 −9, −27, −45 MPa | 볼트의 힘과 이음의 힘 |
| `multiphysics_cold_plate3d`, `multiphysics_cooled_busbar3d`, `multiphysics_cooled_busbar_feedback3d` | 입구에 닿은 자리까지 뜨거운 금속의 온도 상승 | 38.2, 37.1; 35.8, 34.7; 76.5, 74.6 K | 판 앞에 빈 통로를 두면 상승에 끝값이 있고, 계산해 본 것에서는 첫 값과 3 % 안입니다 |
| `hygrothermal_strip3d` | 계면 가장자리의 최대 응력 | 42, 52 MPa | 휨 |
| `random_vibration_cantilever` | 붙잡은 모서리의 최대 RMS 응력 | 2.06, 2.27 MPa | RMS 변위와 가속도 |
| `response_spectrum_cantilever` | 붙잡은 모서리의 가로 방향 최대 응력 | 크기 5분의 4에서 yy 0.64, 0.70; xy 0.31, 0.40 MPa | 변위, 밑면 전단력 |
| `published_absorbing_channel` | 최대 압력 | 0.45, 0.63 Pa | 농도, 유량 |
| `plasticity_load_cases` | 붙잡은 모서리의 최대 등가 소성 변형률 | 0.0039, 0.0045, 0.0053 | 변위, 힘 |
| `two_blocks_sliding` | 위 블록 모서리 밑, 아래 블록의 최대 응력 | 9.9, 12.3, 14.7 MPa | 힘(아래) |
| `verification_plate_lens` | 판 모서리의 최대 전기장 | 0.44, 0.45, 0.61 MV/m | 발표된 값과 견준 초점과 경로 |
| `sliding_block_on_plane` | 블록 모서리의 최대 접촉 압력과 응력 | 3.0, 4.0, 5.4와 1.6, 1.9, 2.1 MPa | 힘, 가운데 밑의 압력 |
| `explicit_bar_impact`, `explicit_taylor_bar` | 속도와 접촉력의 최대 | 2.2, 2.9, 3.7 m/s; 출력 간격을 반으로 하면 32, 52 kN | 평균한 힘, 접촉 시간, 마지막 모양 |

그런 입구나 덮개가 있는 유동 실행은 이것을 스스로 말합니다(`I-CORNER-MAXIMA`, [까닭](flow2d.md#결과)). 최대 압력이 열린 끝에 있는 `transient_channel_startup`과 `published_duct_startup`은 말하지 않습니다. 선형 탄성 부품의 3D 실행도
최대 응력이 그런 모서리에 있으면 말합니다(`I-STRESS-UNBOUNDED`, [까닭](mesh_check.md#3d-실행이-스스로-말하는-것)). 접촉, 소성, 판과 셸, 전기장 같은 다른 유형에는 이런 알림이 없습니다. 거친 3D 메시의 정상 열과 전류를 알리는 `W-HEAT-RESOLUTION`과 `W-CURRENT-RESOLUTION`을 내는 예제는 없습니다.

전압, 전류, 온도가 계단처럼 바뀐 직후의 값은 시간 간격에도 끝이 없습니다. `transient_eddy3d_rod_step`, `transient_eddy3d_coaxial_line_sine`,
`transient_eddy_busbar_pair`, `transient_eddy_coil_over_plate`의 최대 전압과 최대 손실은 간격을 줄일수록 커집니다. 이 넷은 `W-CURRENT-STEP` 경고를 받아들여
둔 문서입니다. `joule_strip_warmup3d`, `moisture_compound3d`, `hygrothermal_strip3d`의 첫 단계에 들어오는 열이나 수분도 같습니다. 합계는 그렇지 않습니다.
`porous_terzaghi_column`, `published_strip_load_consolidation`, `published_water_table_recharge`, `richards_*` 문서의 처음 몇 단계 유량도 같습니다.

## 수렴하지만 예제의 메시에서는 벗어난 값

| 예제 | 값 | 예제 | 참값과 구한 방법 | 남겨 둔 까닭 |
|---|---|---|---|---|
| `motor_bracket_modes` | 처음 네 진동수 | 464.8, 924.5, 2769, 3877 Hz | 410, 802, 2426, 3702 Hz: [10절점 사면체](mechanics_connections3d.md#받침-위의-모터) | 링크와 스프링은 1차 사면체만 받습니다. 실행이 경고합니다 |
| `plate_laminate_reserve` | 최소 여유 배수 | 1.757 | 약 1.51: 한 변 48, 96칸의 1.631과 1.570을 크기 0까지 연장 | 붙잡은 변 옆 삼각형의 가운데에서 읽으므로, 칸의 크기에 비례해서만 가까워집니다 |
| `shell_laminate_cylinder` | 최소 여유 배수 | 10.77 | 약 8.9: 칸을 1.5, 2, 2.5배로 하면 10.10, 9.81, 9.59 | 같음 |
| `shell_ply_discount_panel` | 첫 층 파손; 최종 하중 배수 | 1.644; 5.93 | 1.32보다 작음; 4.74보다 작음(한 변 24칸) | 같음. 문서가 얼마나 틀리는지 적고 경고를 받아들입니다 |
| `cyclic_fan_blade_force` | 최대 변위 | 51.1 µm | 약 54 µm: 7, 5, 2.8 mm 요소에서 52.1, 53.0, 54.1 µm | 4 % 안에 드는 메시가 2.3배 걸립니다 |
| `cyclic_fan_modes` | 셋째 모드의 `coriolis_shift` | 2.23 rad/s까지 | 1.66 rad/s: 요소 크기 절반 | 짧게 돌도록 고른 10 mm 메시입니다. 진동수는 3.1 % 안에서 맞습니다 |
| `topology_cantilever2d` | 설계의 최대 변위 | 0.709 mm | 요소 크기 절반에서 0.664 mm, 다른 설계 | 60번 고친 뒤에도 설계가 끝나지 않았습니다(`W-ITERATION-LIMIT`). 컴플라이언스는 1.7 % 달라집니다 |
| `joule_strip_warmup3d` | 60 s에 남은 열 | 2.89 J | 약 2.3 J: 시간 간격을 2분의 1, 3분의 1로 하면 2.59, 2.49 J | 띠가 거의 식은 때입니다. 차이는 들어간 278 J의 0.2 %입니다 |
| `multiphysics_cooled_busbar3d` | 압력 손실 | 0.557 Pa | 크기 3분의 2에서 0.594 Pa | 문서가 그 경고를 받아들입니다. 구리의 온도 상승은 3 % 달라집니다 |
| `fsi_flap_startup` | 마지막 시각에 바닥이 받는 마찰력 | 0.115 N/m | 크기 절반에서 0.125 N/m | 끝단의 움직임은 5 % 안에서 같습니다 |
| `finite_plasticity_cavity_block` | 빈 곳 둘레의 최대 등가 소성 변형률 | 0.075 | 크기 3분의 2에서 0.082 | 더 가까워지는 메시가 몇 배 걸립니다. 변위는 맞습니다 |
| `compressible_conical_nozzle` | 최소 압력과 밀도 | 37.9 kPa; 0.92 kg/m³ | 크기 절반에서 34.6 kPa; 0.86 kg/m³ | 고운 메시가 몇 배 걸립니다. 최대 압력과 마하수는 맞습니다 |
| `richards_dam_rain` | 비탈이 받아들인 비 | 2.11 L/m | 시간 간격 절반에서 1.99 L/m | 실행이 간격과 메시를 판정하지 않았다고 말합니다. 유출은 0.2 % 달라집니다 |
| `plate_mindlin_square` | 최대 폰 미제스 응력 | 25.1 MPa | 약 27.4 MPa: 칸을 2, 4배로 하면 26.2, 26.8 MPa | 붙잡은 변 옆 삼각형의 가운데에서 읽습니다 |
| `shell_scordelis_lo_roof` | 최대 폰 미제스 응력 | 344 kPa | 약 365 kPa: 칸을 1.5, 2.5배로 하면 351, 357 kPa | 같음 |
| `shell_cross_ply_panel` | 지지의 모멘트 | 4.02 N m | 약 3.8 N m: 칸을 1.5, 2.5배로 하면 3.94, 3.87 N m | 처짐은 맞습니다 |
| `em_electrostatics3d_spherical_capacitor` | 최대 전기장 | 365 V/m | 400 V/m, 닫힌 식; 크기 3분의 2와 절반에서 377, 382 V/m | 사면체 안의 전기장은 한 값이고, 가장 큰 것은 안쪽 공의 표면에 있습니다. 정전 용량은 맞습니다 |
| `two_blocks_sliding` | 접촉력 | 1196 N | 1112 N보다 작음: 크기 3분의 2와 절반에서 1136, 1112 N | 고운 메시가 몇 배 걸립니다 |
| `thin_film_journal_bearing` | `right`로 나가는 유량 | 0.67 cm³/s | 0.60 cm³/s보다 작음: 크기 2분의 1, 4분의 1에서 0.65, 0.60, 더 작아지는 중 | 하중과 압력은 맞습니다 |
| `published_journal_bearing` | 양 끝으로 나가는 유량 | 2.50 cm³/s | 약 2.65 cm³/s: 크기 2분의 1, 4분의 1에서 2.57, 2.61 | 압력, 힘, 마찰은 이 메시에서 맞습니다 |
| `cohesive3d_end_loaded_split` | 한쪽 옆면에서 균열이 자란 길이 | 3.68 mm | 고운 메시들에서 3.50~3.58 mm | 요소 하나씩 움직입니다 |
| `buoyant_cube3d` | Nusselt 수 | 1.96 | 약 2.1: 고운 메시에서 2.04, 2.05 | 유형의 문서가 6 mm는 거칠다고 말하고, 실행이 경고합니다 |
| `conjugate_block_duct3d` | 블록의 평균 온도 상승; 열전달 계수 | 16.1 K; 2440 W/(m² K) | 16.9 K보다 큼; 2330보다 작음: 크기 3분의 2와 절반에서 16.6, 16.9 K와 2370, 2330, 아직 움직이는 중 | 고운 메시가 몇 배 걸립니다. 문서가 메시에 관한 경고를 받아들입니다 |
| `published_felix_brick` | 코일의 최대 전압 | 0.430 V | 약 0.46 V: 크기 3분의 2와 절반에서 0.442, 0.448 V | 견주는 값인 전류의 최대는 맞습니다. 실행이 코일의 메시를 경고합니다 |
| `thermoviscous_resonator` | 일곱째 진동수에서 열전도로 잃는 에너지 | 25 µW/m | 크기 4분의 1에서 23 µW/m | 벽의 얇은 층 때문입니다. 전체 손실은 5 % 안에서 맞습니다 |
| `contact_sphere_on_block` | 힘; 최대 접촉 압력 | Hertz보다 10 % 큼; Hertz의 1.8배 | [Hertz 식](mechanics_contact3d.md) | 접촉 끝까지 요소가 2.8개입니다. 문서가 이 크기를 적고 경고를 받아들입니다 |
| `multiphysics_coolant_pressure3d` | 덮개가 들리는 높이 | 0.328 µm | 보 이론 0.40 µm; 크기 3분의 2에서 0.366 µm | 덮개 두께에 1차 사면체 넷입니다. 문서가 이 크기를 적고 경고를 받아들입니다 |
| `buoyant_double_glazing3d` | 최대 속력 | 31.2 mm/s | 크기 3분의 2에서 33.1 mm/s, 더 커지는 중 | 벽의 층이 거칠다고 실행이 경고합니다(`W-THERMAL-LAYER`) |
| `thermoviscous_microphone_gap` | `right`의 압력과 임피던스 | 0.24 Pa; 9.5 Pa s/m | 크기 절반에서 0.05 Pa; 2.0 Pa s/m, 더 작아지는 중 | 둘 다 틈 안의 값에 견주어 작은 나머지입니다 |
| `em_driven3d_matched_layer` | 층이 되돌려 보내는 양의 추정 | 0.00035 | 크기 3분의 2에서 0.00015 | 오차의 추정값입니다. 산란 계수 자체는 맞습니다 |
| `published_tesla_cell` | 공진 옆 S의 허수부 | 1300.84 MHz에서 0.040 | 크기 절반에서 0.094, \|S\| = 1 | 공진이 조금 옮겨 갑니다. 문서가 `W-WAVELENGTH-MESH`를 받아들입니다 |
| `explicit_sphere_indentation` | 접촉의 에너지; 마찰로 잃은 에너지 | 0.32; 0.0016 mJ | 크기 3분의 2에서 0.27; 0.0001 mJ | 실행 전체 17 mJ의 2 % 아래입니다. 힘은 5 % 달라집니다 |
| `laminate_damage_strip` | 변형 에너지; 손상으로 잃은 에너지 | 0.052; 0.118 mJ | 크기 절반에서 0.093; 0.094 mJ | 띠가 어디서 갈라지는지가 메시에 따라 달라집니다. 문서가 그 경고를 받아들입니다 |
| `laminate_damage_open_hole` | 첫 손상; 그때까지의 최대 힘 | 247; 580 N | 크기 절반에서 201; 453 N | 문서가 그 경고를 받아들입니다 |

물체 표면 가까이에서는 `surface_crack_plate`, `verification_surface_crack_half_circle`, `verification_surface_crack_semi_ellipse`의 전단 성분 K_II와 K_III도 메시에
따라 달라집니다. 그 값은 K_I의 0.5 %보다 작고, K_I는 발표된 식과 5 % 안에서 맞습니다.

## Studio의 예제

[Studio](workspace.md)의 예제 가운데 아홉은 이 폴더에 없습니다. 아홉 모두 5 % 안에서 맞습니다. 나머지는 위의 문서들입니다.

## Python 예제

[`examples/galerkin`](../../../../../../examples/galerkin)의 스크립트는 메시를 스스로 줄여 가며 보이거나 닫힌 해나 발표된 값과 견줍니다. 하나만 다릅니다.
`substructured_frame_3d.py`는 남긴 모드 수에 따라 모드가 자리 잡는 모습을 보입니다. 팔의 두께가 1차 요소 둘이라 첫 탄성 모드 2462 Hz가 고운 메시에서 약 1945 Hz로
내려갑니다. `bonded_heater_3d.py`와 `elastic_interface_heater_3d.py`는 기본 메시가 거칠다고 스스로 말하고 `--refined`를 받습니다.

## 2027-01-02에 바꾼 예제

| 예제 | 값 | 전 | 지금 | 참값 | 시간 전, 지금 |
|---|---|---|---|---|---|
| `motor_bracket_modes` | 첫 진동수 | 593.8 Hz | 464.8 Hz | 410 Hz | 0.69, 1.3 s |
| `piezoelectric_bimorph` | 최대 변위 | 4.54 µm | 6.87 µm | 6.9 µm: 0.5 mm 10절점 사면체 | 0.6, 0.9 s |
| `transient_eddy_capacitor_discharge` | 최대 손실 | 202 W | 191 W | 187 W: 판 0.17 mm, 코일과 공기 0.4 mm | 3.7, 2.4 s |
| `prestressed_harmonic_tension_bar` | 공진 양옆 두 진동수의 진폭 | 1300, 1350 Hz에서 69.3, 56.4 µm(2.5 mm 요소에서 76.5, 52.3 µm) | 1250, 1400 Hz에서 22.7, 20.1 µm | 23.4, 19.6 µm: 2.5 mm 요소, 독립으로 푼 값도 같음 | 2.7, 2.7 s |
| `cohesive_double_cantilever_beam` | 균열이 자란 길이 | 2.97 mm | 2.73 mm | 2.70 mm: 0.125 mm 요소 | 1.7, 2.9 s |
| `cantilever_frequency_response_3d.py` | 정적 진폭; 첫 모드 | 2.86 µm; 719.9 Hz | 3.19 µm; 681.1 Hz | 3.19 µm; 681.0 Hz: 10절점 사면체 1,296개 | 4.8, 1.0 s |
| `cantilever_random_vibration_3d.py` | 끝단 움직임; 첫 모드 | 16.2 µm; 752 Hz | 19.4 µm; 688 Hz | 686.8 Hz: 10절점 사면체 1,296개 | 0.6, 0.6 s |
| `structural_transient_3d.py` | 첫 모드; 끝단의 최대 변위 | 764.0 Hz; 2.58 µm | 682.1 Hz; 2.98 µm | 681.0 Hz; 2.99 µm: [독립 해](../galerkin/structural_transient3d.md) | 2.9, 1.8 s |
