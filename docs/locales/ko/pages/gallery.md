# 예제 갤러리

[English](../../../gallery.md) | **한국어**

작은 예제 세 개입니다. 각 그림은 이 레포의 입력을 쓰는 스크립트 하나가 그립니다.
기능이 무엇을 만드는지 보여 주는 것이며 수용 근거가 아닙니다. 고정된 기준은
항목마다 연결한 검증 문서에 있습니다.

[설치](overview.md) 뒤 test extra(`galerkin-refsol`)와, ParaView 출력이 필요하면
export extra(`meshio`)를 갖춘 상태에서 레포 루트에서 모든 그림을 다시 만듭니다.

```bash
python examples/simcase/gallery.py gallery-out
```

출력 폴더는 새것이거나 비어 있어야 합니다. 스크립트는 아래에 인용한 숫자를
`gallery.json`에도 씁니다. `--quick`은 거친 메시를 쓰며 시험이 이 모드를 돌립니다.
여기 그림은 Linux, Python 3.12, NumPy 2.5, SciPy 1.18, Matplotlib 3.11,
Pillow 12.3에서 만들었습니다.

## 판의 과도 열전도

![내부 발열 판의 60초 동안 온도](../../../gallery/heated_plate.webp)

한 변 10 cm의 정사각형 판에 2 MW/m³의 균일한 내부 발열이 있습니다. 왼쪽과 아래
변은 300 K로 고정하고 나머지 두 변은 단열이며, 처음 온도는 300 K입니다.
열전도도 237 W/(m K)와 체적 열용량 2.42 MJ/(m³ K)는 알루미늄의 대표적인 편람
값으로, 근사 예제 입력입니다. 32 × 32 메시를 60초까지 저장 시각 81개로 풀며,
먼 모서리는 323.3 K(+23.3 K)에 이르며 아직 천천히 오르는 중입니다.

- 입력: [`gallery_heated_plate.json`](../../../../examples/simcase/gallery_heated_plate.json)
  (`thermal.transient2d`). [마지막 장면 정지 그림](../../../gallery/heated_plate.png)도 둡니다.
- `meshio`가 설치돼 있으면 같은 결과를 ParaView 시간 시리즈
  `heated_plate_paraview/fields.pvd`로도 씁니다
  ([ParaView로 보기](packages/simcase/overview.md#paraview로-보기) 참고).
- 검증: [과도 열전도 검증](packages/galerkin/transient_heat_validation.md).
  이 사례 자체는 메시·시간 간격 수렴을 확인하지 않았습니다.

## 동축 정전기와 메시 수렴

![동축 도체 사이 전위와 세분화에 따른 L2 오차](../../../gallery/coax.png)

안쪽 도체(반지름 1, 1 V)와 바깥 도체(반지름 3, 0 V) 사이 전위의 정확한 해는
V = ln(3/r)/ln 3입니다. 스크립트는 P1 요소로 메시 네 개에서 풀고 반지름 방향
요소 크기에 대한 L2 오차를 그립니다. 오차는 2.4 × 10⁻²에서 4.1 × 10⁻⁴로 줄고 마지막
수렴 차수는 1.99로, 기대한 2차와 맞습니다.

- 입력: Python API(`annulus_mesh`, `l2_error`와 내부 커널
  `galerkin.kernels.assemble_stiffness`, `solve_dirichlet`), [`coax_convergence.py`](../../../../examples/galerkin/coax_convergence.py)와 같은 방식.
- 검증: [솔버 검증](packages/galerkin/milestone_validation.md)의 M1.

## 3D 직육면체 공진기 모드

![중간 단면에서 네 공진 모드의 전기장 크기](../../../gallery/box_cavity.png)

완전 도체 벽의 1 × 0.6 × 0.4 m 진공 상자를 30 × 18 × 12로 나눈 메시에서 300 MHz에
가장 가까운 모드 네 개를 구합니다. 각 그림은 중간 단면 z = 0.2 m를 지나는
사면체들의 |E| 평균이며 모드마다 정규화했습니다. 세 변 길이가 달라 이 네 모드는
축퇴되지 않습니다. 주파수를 `galerkin-refsol`의 해석적 상자 모드와 비교합니다.

| 모드 (m, n, p) | 계산 [MHz] | 해석 [MHz] | 상대 차이 |
|---|---|---|---|
| (1, 1, 0) | 291.27 | 291.35 | −0.027% |
| (2, 1, 0) | 390.13 | 390.24 | −0.030% |
| (1, 0, 1) | 403.26 | 403.61 | −0.086% |
| (0, 1, 1) | 450.13 | 450.38 | −0.056% |

- 입력: [`gallery_box_cavity.json`](../../../../examples/simcase/gallery_box_cavity.json)
  (`em.cavity3d`, `near_target` 탐색;
  [탐색 의미](packages/simcase/cavity3d.md) 참고).
- 검증: [공진기 API, 단위, 수렴](packages/galerkin/cavity_solver.md).

## 따라 하기 예제

안내마다 스크립트 하나, 그 스크립트가 계산한 그림, 입력·결과·한계를 설명하는 쪽이 있습니다. 스크립트는 따로 실행하며
PNG 하나를 씁니다.

| 안내 | 스크립트 | 그림에 담긴 것 |
|---|---|---|
| [첫 냉각 해석: 공기 채널 속의 칩](packages/galerkin/conjugate_heat_tutorial.md) | [`chip_cooling_channel.py`](../../../../examples/galerkin/chip_cooling_channel.py) | 공기 속력, 공기·기판·칩의 온도 |
| [첫 유도 가열 해석: 코일 속의 금속 봉](packages/galerkin/induction_heating_tutorial.md) | [`induction_heated_rod.py`](../../../../examples/galerkin/induction_heated_rod.py) | 봉의 와전류 손실 밀도와 정상 온도 |
| [첫 배치 최적화: 단단한 외팔보](packages/galerkin/topology_optimization_tutorial.md) | [`cantilever_layout.py`](../../../../examples/galerkin/cantilever_layout.py) | 최적화한 재료 배치와 갱신마다의 순응도 |
| [첫 전동기 해석: 자속선과 토크](packages/galerkin/rotating_machine_tutorial.md) | [`magnet_motor_torque.py`](../../../../examples/galerkin/magnet_motor_torque.py) | 자속선과 회전자 각도에 따른 토크 |
| [첫 음향 해석: 소음기](packages/galerkin/acoustics3d_tutorial.md) | [`muffler_transmission_loss.py`](../../../../examples/galerkin/muffler_transmission_loss.py) | 소음기 내부 압력, 투과 손실과 평면파 식의 비교 |
| [첫 응고 해석: 차가운 벽에서 자라는 얼음](packages/galerkin/phase_change_tutorial.md) | [`freezing_front.py`](../../../../examples/galerkin/freezing_front.py) | 온도와 얼음 두께, 계산값과 정확해 |
| [첫 접촉 해석: 블록을 누르는 롤러](packages/galerkin/contact2d_tutorial.md) | [`roller_contact.py`](../../../../examples/galerkin/roller_contact.py) | 롤러 아래의 전단 응력, 접촉 압력과 Hertz 식의 비교 |
| [첫 정전기 해석: 회로 기판 위의 두 배선](packages/galerkin/electrostatics_tutorial.md) | [`coupled_traces.py`](../../../../examples/galerkin/coupled_traces.py) | 두 배선 주변의 전위와 간격에 따른 결합 |
| [첫 과도 유동 해석: 돌기 시작한 축 주변의 기름](packages/galerkin/transient_navier_stokes_tutorial.md) | [`shaft_spin_up.py`](../../../../examples/galerkin/shaft_spin_up.py) | 세 시각의 기름 속력, 계산값과 정확해 |
| [첫 대변형 해석: 크게 휘는 무른 띠](packages/galerkin/hyperelasticity3d_tutorial.md) | [`soft_strip_bending.py`](../../../../examples/galerkin/soft_strip_bending.py) | 휜 모양, 끝의 처짐과 선형 이론의 비교 |
| [첫 하중 진동 해석: 음이 바뀌는 띠](packages/galerkin/prestressed_modes3d_tutorial.md) | [`heated_strip_modes.py`](../../../../examples/galerkin/heated_strip_modes.py) | 데운 정도에 따른 띠의 첫 진동수와 그 제곱 |
| [첫 회전체 진동 해석: 날개는 언제 공진할까?](packages/galerkin/rotating_modes3d_tutorial.md) | [`spinning_blade.py`](../../../../examples/galerkin/spinning_blade.py) | 날개의 캠벨 선도와 속도에 따른 첫 진동수 |
| [첫 정전 구동 해석: 전압에 끌려 내려앉는 보](packages/galerkin/electrostatic_actuation_tutorial.md) | [`beam_pull_in.py`](../../../../examples/galerkin/beam_pull_in.py) | 풀인 순간의 보와 전압에 따른 처짐 |
| [첫 광선 추적: 빛을 모으는 평평한 막대](packages/galerkin/ray_tracing_tutorial.md) | [`graded_rod_lens.py`](../../../../examples/galerkin/graded_rod_lens.py) | 굴절률이 변하는 막대 속의 광선과 높이에 따른 초점 |
| [첫 3D 열 문서: 냉각판 위의 칩](packages/simcase/thermal_steady3d_tutorial.md) | [`chip_stack.py`](../../../../examples/simcase/chip_stack.py) | 칩 아래 층들을 지나는 온도, 실행 결과와 손 계산 |
| [첫 3D 응력 문서: 하중을 받는 강철 팔](packages/simcase/mechanics_elasticity3d_tutorial.md) | [`elastic_arm.py`](../../../../examples/simcase/elastic_arm.py) | 휜 팔의 응력, 그리고 보 이론과 비교한 처짐 |
| [시간에 따른 첫 3D 열 문서: 데워지는 칩](packages/simcase/thermal_transient3d_tutorial.md) | [`chip_warmup.py`](../../../../examples/simcase/chip_warmup.py) | 전원을 켠 뒤 칩의 온도, 실행 결과와 손 계산, 짧은 시간 간격과 긴 시간 간격 |
| [첫 3D 열응력 문서: 두 금속을 붙인 띠](packages/simcase/mechanics_thermoelastic3d_tutorial.md) | [`bimetal_strip.py`](../../../../examples/simcase/bimetal_strip.py) | 데운 강철·황동 띠의 처짐, 그리고 두 금속을 지나는 응력 |
| [첫 3D 진동 문서: 강철 팔의 울림](packages/simcase/mechanics_modes3d_tutorial.md) | [`arm_modes.py`](../../../../examples/simcase/arm_modes.py) | 한쪽 끝을 붙잡은 팔의 가장 낮은 여섯 움직임과 진동수 |
| [첫 3D 줄 발열 문서: 232 A가 흐르는 구리 띠](packages/simcase/joule3d_tutorial.md) | [`current_strip.py`](../../../../examples/simcase/current_strip.py) | 전류가 흐르는 띠를 따라 본 온도, 데워지고 식는 과정 |
| [첫 수분 문서: 습한 공기 속의 구리 위 플라스틱](packages/simcase/moisture3d_tutorial.md) | [`damp_strip.py`](../../../../examples/simcase/damp_strip.py) | 네 주 동안 봉지재에 차는 수분, 부푸는 띠의 휨 |
| [첫 단위 셀: 구리 비아가 있는 회로 기판](packages/simcase/homogenization_tutorial.md) | [`via_cell.py`](../../../../examples/simcase/via_cell.py) | 기판 비아 둘레의 온도, 비아 방향과 가로 방향의 열전도율 |
| [첫 버스바 계산: 두 구리 막대의 교류](packages/simcase/em_eddy_current_tutorial.md) | [`busbar_losses.py`](../../../../examples/simcase/busbar_losses.py) | 두 주파수에서 두 막대의 전류 밀도와 손실 |
| [첫 절연 계산: 기름과 프레스보드에 건 직류 전압](packages/simcase/em_electroquasistatic_tutorial.md) | [`charging_insulation.py`](../../../../examples/simcase/charging_insulation.py) | 시간에 따른 두 절연층의 전기장, 실행 결과와 공식 |

## 한계

- 스크립트의 확인은 그림이 망가지지 않았는지를 막는 것입니다. 판이 데워져야 하고,
  동축 수렴 차수는 1.8보다 커야 하며, 공진 주파수는 1% 안에서 맞아야 합니다.
  검증 기준이 아닙니다.
- 이 갤러리에는 재료 영역 그림이 없습니다. 저장한 정상·과도 영역 결과는
  [VTU/PVD 내보내기](packages/simcase/thermal_regions2d.md)를 지원합니다.
- 그림 파일은 [자산 목록](assets.md)에 있습니다.
