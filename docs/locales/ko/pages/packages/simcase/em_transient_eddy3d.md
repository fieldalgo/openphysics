# 3D 과도 와전류(`em.transient_eddy3d`)

[English](../../../../../packages/simcase/em_transient_eddy3d.md) | **한국어**

[문서 홈](../../index.md)

`em.transient_eddy3d`는 `3d` 구성 요소 하나에서 선형 와전류를 정지 상태부터 시간 영역으로 풉니다. 연구의 균일한 시각에
걸쳐 최저차 Nédélec 사면체에서 [`galerkin.transient_eddy_current3d`](../galerkin/transient_eddy_current_3d.md)를 BDF2(기본)
또는 후진 Euler로 부릅니다. 기하·메시 경로·경계 이름·재료·포트·자속벽은 [`em.eddy_current3d`](em_magnetic3d.md)의 것이고,
구동과 시계열은 [`em.transient_eddy2d`](em_transient_eddy2d.md)의 것입니다. 명령줄과 API 종류이며, Studio는 돌리지 않습니다.

```python
from simcase import Document, run

line = run(Document.load("examples/simcase/transient_eddy3d_coaxial_line_sine.json"))
line.time                         # (K + 1,) s; 0번은 정지 상태
line.current, line.voltage        # (K + 1, 포트) A, V, 도체 다음 코일
line.magnetic_flux_density        # (K + 1, T, 3) T, 사면체마다
line.current_density              # (K + 1, T, 3) A/m^2, sigma E
line.joule_power                  # (K + 1,) W
rod = run(Document.load("examples/simcase/transient_eddy3d_rod_step.json"))
rod.voltage[:, 0]                 # 10 A 계단 뒤 솔레노이드 단자 전압
```

[`transient_eddy3d_coaxial_line_sine.json`](../../../../../../examples/simcase/transient_eddy3d_coaxial_line_sine.json)은
[`eddy_current_coaxial_line.json`](../../../../../../examples/simcase/eddy_current_coaxial_line.json)의 동축선으로, 구리 내부
도체에 17,469 Hz(표피 깊이가 반지름의 절반인 주파수)의 10 A 정현(위상 90°)을 흘리고 두 주기를 100 걸음으로 풉니다.
[`transient_eddy3d_rod_step.json`](../../../../../../examples/simcase/transient_eddy3d_rod_step.json)은
[`induction_rod_in_solenoid.json`](../../../../../../examples/simcase/induction_rod_in_solenoid.json)의 긴 솔레노이드 속
구리 막대에 10 A 전류 계단을 주고, 확산 시간 τ = μ0σa² = 72.9 µs 하나를 100 걸음으로 풉니다.
두 문서 모두 소스에서 빌드하는 3D 메셔 `meshloom`이 필요합니다([필요한 형상](../../capabilities.md#meshloom이-필요한-3d-형상)).

## 키

| 키 | 뜻 |
|---|---|
| `physics.<n>.coils` | 다발 솔레노이드 `{이름: 코일}`. [`em.eddy_current3d`](em_magnetic3d.md#키)의 기하 키(`type`, `center`, `inner_radius`, `outer_radius`, `zmin`, `zmax`, `turns`)와 구동 하나: `"current"`(A), 또는 `"voltage"`(V)와 `"resistance"`(Ω, > 0, 이때 필수) |
| `physics.<n>.conductors` | 고체 도체 `{이름: {"region": r, "terminals": [유입, 유출], "current": I}}`, 또는 단자 사이의 `"voltage": V` |
| `physics.<n>.flux_walls` | n × A = 0인 경계 이름. 도체가 있으면 필수(단자가 그 위에 있음). 나머지 바깥 면은 자연 조건(n × H = 0) |
| `physics.<n>.time_integration` | `"bdf2"`(기본) 또는 `"backward_euler"` |
| `materials.<m>.electrical_conductivity` | S/m, ≥ 0, 상수; 없으면 0 S/m. 코일 영역에는 없음 |
| `materials.<m>.relative_permeability` | 실수, > 0; 없으면 1 |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, 균일 간격([반올림까지](../galerkin/transient_eddy_current.md#시간-격자)), 시각 최대 20,001개 |
| `mesh.element_size` | 필수. 특징의 `element_size`가 그 영역을 세분 |

구동은 `em.transient_eddy2d`와 같습니다: 상수(첫 걸음부터 작용), `{"waveform": "sine", "amplitude", "frequency",
"phase"}`(진폭 · sin(2πft + 위상)) 또는 `{"waveform": "table", "time": [...], "values": [...]}`(구간 선형, 양 끝에서
유지). 포트마다 구동을 꼭 하나 적습니다. 포트는 1–8개이고, 도체가 먼저, 다음 코일이며, 각각 문서 순서입니다.

이름으로 거부: `frequency`(주파수 하나는 `em.eddy_current3d`), `bh_model`과 `remanent_flux_density`(선형 재료만),
`element_order`, `prescribed_temperature`, `initial_magnetic_vector_potential`(정지 상태에서 시작), physics 항목의 전도도·
투자율. 메시 전에 값으로 거부:
- 포트가 없거나 8개를 넘음;
- 구동이 둘이거나 없는 포트;
- 저항 > 0이 없는 전압 구동 코일, 또는 고체 도체의 저항;
- 범위를 벗어난 코일 값(시간 조화 종류와 같음);
- 구성 요소의 영역이 아닌 도체 영역, 서로 다른 경계 이름 둘이 아닌 단자;
- `flux_walls` 없는 도체;
- 잘못된 파형(2D 종류의 문구);
- 균일하지 않거나 20,001개를 넘는 연구 시각;
- 과도가 아닌 연구.

메시 뒤, 풀이 전:
- 자속벽 위에 있지 않은 단자;
- 끝이 메시 변을 자르거나, 전류가 없거나, 전도 사면체를 지나는 코일;
- 시계열이 2 GiB를 넘는 실행. E개 변과 T개 사면체에 대해 8 (K + 1)(3E + 6T) 바이트이며, 메시지는 두 수를 적고 연구 시각을
  줄이거나 메시를 거칠게 하라고 합니다.

`simcase.solve_transient_eddy3d(document, mesh)`는 `build_thermal3d_mesh`의 메시(또는 `mesh3d_from_arrays`로 다시 읽은
메시)에서 풀고, 메시 시간 없이 `run`의 결과와 비트 단위로 같습니다.

## 결과

`em.transient_eddy3d-result-v1`, 배치 `em-transient-eddy3d-p1-tet-v1`, `summary.json`·`fields.npz`·`model.json`·
`log.txt`로 저장합니다.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m | 메시 |
| `relative_permeability`, `electrical_conductivity` | (T,) | 1, S/m | |
| `time` | (K + 1,) | s | |
| `magnetic_flux_density` | (K + 1, T, 3) | T | 사면체와 시각마다 |
| `current_density` | (K + 1, T, 3) | A/m² | 사면체의 σE(다발 코일 전류는 넣지 않음) |
| `current`, `electric_potential`(포트 전압) | (K + 1, 포트) | A, V | 포트와 시각마다 |
| `joule_power`, `magnetic_energy` | (K + 1,) | W, J | 손실 ∫σ\|E\|²에 코일 저항의 R I²를 더한 값, ½ aᵀKa |

요약은 포트마다 구동, 마지막 시각의 전류·전압과 가장 큰 크기, 마지막 시각의 손실·에너지와 가장 큰 손실을 줍니다.
`magnetic_field()`는 B / (μ0 μr)입니다.

## 검증

`tests/simcase/test_em_transient_eddy3d.py`가 구현 전에 등록한(2026-12-22) 확인을 담습니다. K2와 K3의 기준은 이 문서들에서
방법을 탐침한 뒤 탐침 값의 2–10배나 그 추세로 정했고, 나머지는 눈가림입니다. 기하는 3D 자기 종류의 것입니다(막대
a = 1 mm, 틈 1.5 mm까지, 권선 2 mm까지, 외피 3 mm까지, 높이 0.5 mm). 메시 L0, L1, L2의 `element_size`는 0.5, 0.354,
0.25 mm이고 막대는 그 절반입니다. Linux에서 Haswell과 SkylakeX OpenBLAS 커널(스레드 하나)로 쟀고, 보인 자릿수까지
같습니다:

| 확인 | 사례 | 기준 | 측정 |
|---|---|---|---|
| K1 | 각 예제 대 시험이 직접 만든 galerkin 호출(자체 권선 장, 벽, 단자, 구동), 다시 읽은 메시에서도 | SHA-256 같음 | 같음 |
| K2 | 동축선 여섯 주기: 마지막 주기의 도체 전압 첫 푸리에 계수 대 `em.eddy_current3d`의 Z · 10 A, 평균 손실 대 ½ Re Z (10 A)² | 주기당 200 걸음에서 ≤ 1e-3; 100 → 200 비 ≥ 3 | 3.08e-4, 1.14e-4; 비 4.00, 3.95 |
| K2, 보고 | 다섯 주기 뒤 남은 시작 과도: 5번째 주기 계수 대 6번째 주기 | — | ≤ 1.5e-13(200 걸음), ≤ 1.3e-13(100 걸음) |
| K3 | 계단 뒤 막대, τ당 100 걸음: 코일 전압 대 V(t) = N πa² B0 Σ (4/τ) e^(−j_n² t/τ), B0 = μ0 N I/h, j_n은 J0의 영점 | 0.5τ에서 L2 ≤ 3e-2이고 L0 → L2로 감소; 0.2τ에서 L2 ≤ 5e-3 | 0.5τ: −2.88e-2, −1.86e-2, −1.01e-2; 0.2τ: −4.1e-4 |
| K3, 보고 | 같은 것을 0.05τ에서(전류 계단 직후 몇 걸음은 τ/100에 묶임) | — | 4.3e-4, −1.37e-2, −1.27e-2 |
| K4 | 일정한 10 A를 30 τ 흘린 동축선 대 같은 메시의 `em.magnetostatics3d` | B·에너지 ≤ 1e-6 | 6.7e-14, 4.9e-15 |
| K5 | 솔레노이드만(막대는 공기), 1 mΩ을 거친 1 V, L은 `em.magnetostatics3d`에서: τ_L, 2τ_L, 5τ_L의 전류 대 (V/R)(1 − e^(−t/τ_L)) | ≤ 1e-4 | −6.1e-6, −3.3e-7, 1.6e-7 |
| K6 | 엔진이 받는 상수·정현(위상 deg와 rad)·표 구동, 모든 시각에서 | 비트 단위 | 같음 |
| K7 | 각 예제를 mm 대신 m로 | ≤ 1e-10 | 충족 |
| K8 | 에너지 수지 ∫ Σ V I dt = W(T) + ∫ P dt(BDF2) | ≤ 1e-2 | 막대 계단 −5.7e-3, K5 −1.5e-6 |
| K9 | 거부, 각각 오류 진단 하나 | 코드와 경로 | 29개 모두 |
| K10 | `explain`, `fix`, 저장 파일 | 충족 | 충족 |

K2에서 첫 푸리에 계수는 여섯째 주기에서 얻으므로, 정지 상태에서의 시작은 다섯 주기(막대 확산 시간 약 네 개) 동안 줄어듭니다.
보고 행은 그중 얼마나 남았는지 보여 줍니다. 0.5τ의 K3 전압은 e^(−j_1² t/τ)처럼 줄어들므로, 그 상대 오차는
[엔진의 구](../galerkin/transient_eddy_current_3d.md#검증)처럼 시간에 따라 커집니다. L0에서 L2로 절반이 됩니다.

결함 넷을 종류의 작업 사본에 하나씩 넣었습니다(K11):

| 주입 | 등록한 판정 | 결과 |
|---|---|---|
| J1 정현 위상의 라디안 값을 도로 읽음 | K6 실패 | 검출(첫 시각에서 구동이 다름) |
| J2 도체 단자를 뒤바꿈 | K2 전압 오차 ≥ 1 | **등록 미달(registered, not met): K2 통과(3.1e-4)**. 단자를 뒤바꾸면 포트의 전류와 전압이 함께 뒤집혀 K2가 비교하는 임피던스가 그대로입니다. 결과 뒤에 확인하니 K1이 이 뒤바꿈을 검출합니다(배열의 SHA-256이 다름) |
| J3 코일 길이를 적힌 숫자 그대로 씀 | K7 실패 | 검출(어긋난 권선이 mm 문서에서 거부됨) |
| J4 코일 저항을 뺌 | K5가 기준의 10배 이상 | 거부로 검출: 엔진이 저항 없는 전압 구동 코일을 거부 |

새 시험은 기본 선택에서 스레드 하나로 26 s 걸립니다. K3의 수렴 열은 slow로 표시했습니다.

## 한계

- 선형 재료만(B-H 곡선·자석 없음), 최저차 Nédélec 사면체, 정지 상태에서 시작, 균일한 시간 걸음.
- z에 평행한 축의 다발 솔레노이드와 자속벽 단자 사이의 고체 도체만. 인가 벽 장, 코일당 저항 하나를 넘는 외부 회로, 운동은
  없습니다.
- 구멍 있는 도체(고리, 구멍 난 판)는 풀 수 없습니다. 엔진의 게이지가 다중 연결 공기 영역을 거부합니다
  ([엔진 한계](../galerkin/transient_eddy_current_3d.md#한계)).
- 시각마다의 배열은 모든 사면체를 모든 시각에 담습니다. 그 크기가 2 GiB를 넘는 실행은 거부합니다.
- Studio는 이 종류를 돌리지 않습니다.
