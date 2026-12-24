# 3D 정상 상태 움직이는 도체(`em.moving_conductor3d`)

[English](../../../../../packages/simcase/em_moving_conductor3d.md) | **한국어**

[문서 홈](../../index.md)

`em.moving_conductor3d`는 `3d` 구성 요소 하나에서 정적 자기장 속을 움직이는 도체의 정상 상태를 풉니다. 직류 코일
아래를 지나는 판(와전류 제동기), 균일 자기장 속에서 도는 회전체가 그 예입니다. 원천은 멈춰 있고 도체에는
J = σ(E + v × B)가 흐릅니다. 최저차 Nédélec 사면체에서
[`galerkin.eddy_current3d`](../galerkin/eddy_current_3d.md#움직이는-도체)를 `angular_frequency=0`, `motion=`으로 부릅니다.
기하·메시 경로·경계 이름·재료·코일·자속 벽은 [`em.eddy_current3d`](em_magnetic3d.md)의 것입니다. Studio의 3D 보기는 파일로 쓴 문서를 열어 실행하며
([Studio: 움직이는 도체](studio_3d.md#움직이는-도체)), 키는 고치지 않습니다.

```python
from simcase import Document, run

brake = run(Document.load("examples/simcase/moving_conductor3d_plate_under_coil.json"))
brake.lorentz_force               # (entries, 3) N: 움직이는 몸마다의 int J x B
brake.body_loss                   # (entries,) W; -F . v와 같음
brake.summary()["motion"]         # 엔진의 Peclet 수, 자속 벽 출구, 표피 셀, 벽의 상
spin = run(Document.load("examples/simcase/moving_conductor3d_rotating_sphere.json"))
spin.lorentz_torque               # (entries, 3) N m, 축 위 점에 대해
spin.current_density              # (T, 3) A/m^2, 사면체의 sigma (E + v x B)
```

[`moving_conductor3d_plate_under_coil.json`](../../../../../../examples/simcase/moving_conductor3d_plate_under_coil.json)은
1 A가 흐르는 100회 솔레노이드(반지름 6–14 mm, 판 위 5–15 mm) 아래를 x 방향 8 m/s로 움직이는 10 mm 알루미늄 판
(σ = 1e6 S/m)이며, w = 2/(μ0σd)에 대해 v/w = 0.05입니다. 판은 x 면을 지나가고, 그 면은 자연 조건으로 둡니다.
[`moving_conductor3d_rotating_sphere.json`](../../../../../../examples/simcase/moving_conductor3d_rotating_sphere.json)은 x 방향
1 mT 균일 자기장 속에서 z축으로 0.686 rad/s 도는 구리 구(a = 100 mm)이며, δ = √(2/(μ0σΩ))에 대해 a/δ = 0.5이고 중심에서
3a 떨어진 자속 벽 안에 있습니다. 구와 그 옆 공기의 요소는 17 mm이고, 더 먼 공기는 40 mm입니다. 구는 소스에서 빌드하는 3D 메셔 `meshloom`이 필요합니다
([필요한 모양](../../capabilities.md#meshloom이-필요한-3d-형상)). 판의 `layers` 구성 요소는 필요하지 않습니다.

## 키

| 키 | 뜻 |
|---|---|
| `physics.<n>.motion` | `{이름: 항목}`, 1–8개. 항목은 `{"region": r, "translation": {"velocity": [vx, vy, vz]}}` 또는 `{"region": r, "rotation": {"axis_point": [x, y, z], "axis_direction": [dx, dy, dz], "angular_velocity": w}}`입니다(길이; 길이 1로 맞추는 방향; rad/s 또는 deg/s, 방향에 대해 오른손 방향). 각 항목은 전도 영역 하나를 한 번만 이릅니다. `layers` 경로에서는 영역이 재료이므로 같은 재료의 두 층이 한 영역입니다. `region`은 층 이름도 받아 그 층만 움직입니다(층이자 재료인 이름은 거부). 떨어진 몸 여럿을 한 운동으로 움직이는 영역에는 항목의 `region`에 개수와 함께 `W-MOVING-BODIES`가 붙습니다 |
| `physics.<n>.coils` | [`em.eddy_current3d` 코일](em_magnetic3d.md#키)의 키와 일정한 `"current"`(A)를 가진 감은 솔레노이드 `{이름: 코일}`. 전류는 부호가 있어 그 부호가 감은 방향입니다(반대 전류의 두 코일이 보통의 브레이크). 0은 거부합니다. 모두 합쳐 여기 하나입니다 |
| `physics.<n>.applied_flux_density` | 자속 벽에 n × A로 거는 균일 자기장 `[Bx, By, Bz]`(T), A = ½ B × (x − c), c는 메시 경계 상자의 중심; `flux_walls`가 필요합니다. 다른 바깥 면은 모두 장에 수직이어야 합니다(아래) |
| `physics.<n>.flux_walls` | n × A를 주는 경계 이름(0, 또는 거는 자기장의 값), 각각 한 번만. 나머지 바깥 면은 자연 조건(n × H = 0)입니다 |
| `physics.<n>.accept_peclet` | `false`(기본) 또는 `true`: 요소 자기 Péclet 수가 1을 넘어도 풂 |
| `physics.<n>.accept` | `{코드: 이유}`: 실행의 `W-MOVING-*`와 `W-COIL-RESOLUTION` 경고를 인정해 `run --strict`가 통과시키게 합니다 |
| `materials.<m>.electrical_conductivity` | S/m, ≥ 0, 상수; 없으면 0 S/m. 움직이는 영역은 전도해야 하고, 코일 영역은 전도하지 않습니다 |
| `materials.<m>.relative_permeability` | 실수, > 0; 없으면 1 |
| `study` | 없음, 또는 `{"type": "single"}`: 정상 상태 풀이 한 번 |
| `mesh.element_size` | 필수. 배경에 구만 있는 구성 요소와 `layers` 경로는 전체에 크기 하나를 받습니다. 다른 피처가 함께 있으면 도는 구 예제처럼 공기 피처와 배경에 `element_size`를 따로 적을 수 있습니다 |
| `mesh.cylinder_rings` | `"staggered"`(기본값, 이름으로 써도 받음) 또는 `"aligned"`. z축 원통에 적용됩니다. `"aligned"`이면 원통 옆면을 meshloom의 `aligned_rings`로 표본화해, 옆면의 모든 삼각형이 축에 평행합니다. 그래서 관이나 막대가 축 방향으로 병진할 수 있습니다. 옆면 가까이의 사면체는 모양이 덜 좋습니다([meshloom](../meshloom/overview.md)): meshloom이 가장 작은 이면각이 15°보다 작은 사면체를 남기면 실행에 그 개수와 함께 이 키에 `W-MESH-SLIVERS`가 붙고(반지름 30 mm 막대, 셀 7 mm: 72,823개 중 8개), 요약의 `mesh`가 `slivers`를 줍니다. 문서 대신 켜지는 일은 없습니다: 운동을 더해도 메시는 바뀌지 않습니다. 원통이 없는 구성 요소에서는 거부됩니다 |

`coils`와 `applied_flux_density` 중 하나만 주세요. 엔진은 힘·토크·손실을 여기마다, 각각 자기 장의 이차식으로 돌려주므로
두 여기의 값은 더해지지 않습니다.

이름으로 거부: `frequency`(시간 조화 운동은 이 종류에 없음), `conductors`(정상 상태에 전압 구동 도체 없음),
`bh_model`과 `remanent_flux_density`(선형 재료; 엔진에 자석 입력이 없음, [한계](#한계) 참고), `element_order`,
`prescribed_temperature`, 코일의 `voltage`나 파형, 물리 항목에 둔 전도도나 투자율. 메시 전에 값으로 거부: 운동 항목이
없거나 8개 넘음; `translation`과 `rotation`을 둘 다 주거나 둘 다 안 줌; 길이 0인 축 방향; 두 항목이 한 영역을 움직임;
전도하지 않는 영역; 원천이 없거나 둘 다 있음; `flux_walls` 없는 `applied_flux_density`; 두 번 이른 자속 벽; `single`이
아닌 연구. 메시 뒤, 풀이 전: 문서가 이르지 않은 영역의 사면체(개수와 영역 id를 들어 거부; 전도도 0으로 조용히 두지
않음); `applied_flux_density`가 있을 때 자속 벽이 아니면서 장과 비스듬한 바깥 면(|n̂ × B̂| > 1e-6), `flux_walls`에서
개수와 법선을 들어 거부: 자연 면은 n × H = 0을 지키는데 균일 장은 면에 수직일 때만 이를 만족하므로 장이 적힌 값이
아니게 됩니다(판의 x면을 자연으로 두면 B = 1 T ẑ가 정지 시 0.49 T; 해가 유일하므로 정지 상태를 푸는 것과 같음); 그리고
엔진의 거부(운동 항목 경로에 엔진 문장 그대로): 운동으로 모양이 바뀜(v 방향 단면이 일정하지 않으면서 도메인
경계를 지나지 않는 이동 몸; 축에 대한 회전체가 아닌 회전 몸), 미끄럼 접촉(움직이는 몸이 다른 도체나 다른 운동 항목과
면·변·절점을 나눔), `accept_peclet` 없이 1을 넘는 요소 Péclet 수(`accept_peclet` 경로).

### μr ≠ 1과 회전체의 규칙

- **μr ≠ 1인 움직이는 몸은 받습니다.** 힘과 토크는 자화에 걸리는 힘이 빠진 로런츠 부분 ∫ J × B뿐이며, 그런 실행마다
  운동 항목에 `W-MOVING-LORENTZ-ONLY`가 붙습니다. 자속 벽이 가까우면, 곧 χ = (μr − 1)/(μr + 2), ρ 몸의 반 크기, d 중심에서
  가장 가까운 자속 벽 절점까지 거리로 χ(ρ/d)² > 0.03이면 `flux_walls`에 `W-MOVING-WALL-IMAGE`도 붙습니다. 엔진은 μr ≠ 1을
  좁은 범위에서만 검증했습니다: μr 50까지, 도는 구, 동심 구 자속 벽([엔진 한계](../galerkin/eddy_current_3d.md#한계)).
  μr은 Péclet 수에 들어가므로, 같은 속도에서 투자성 몸은 비자성 몸보다 고운 메시가 필요합니다.
- **도는 몸**은 엔진의 모양 점검을 통과할 때 받습니다: 다면화 허용 오차 안에서 주어진 축에 대한 회전체이고, 도메인
  경계가 자르지 않아야 합니다. 이 점검은 허용 오차이지 대칭의 증명이 아닙니다: 반지름의 0.15만큼 어긋난 축이 거친
  메시에서 통과했고 손실이 8–14 % 틀렸습니다. 곡면 몸의 거친 메시는 점검을 통과하지 못할 수 있습니다(예제의 구는 요소
  크기 60 mm에서 거부되고 40 mm에서 받음). 다면 옆면은 경고 없이 자속 벽 위에 있어도 됩니다.
- **이동하는 몸**은 v 방향 단면이 일정한 채 도메인 경계를 지나갑니다. 자속 벽으로 도메인을 나가면 면 개수와 함께
  `W-MOVING-FLUX-WALL-EXIT`가 붙습니다: 그 면은 자연 조건으로 두세요. `applied_flux_density`가 있으면 자연 출구 면은
  장에 수직이어야 합니다(아니면 위처럼 거부). 벽을 두고 경고와 함께 결과를 읽거나, 코일로 장을 거세요.
- **축 방향으로 이동하는 원통.** 기본 고리에서는 원통 옆면의 삼각형이 축에 대해 기울어(잰 옆면에서
  |v̂ · n|이 0.02~0.06), 엔진이 운동을 거부합니다.
  - 거부가 가리키는 면이 원통 옆면 위에 있으면, 거부 메시지가 그 원통과 `mesh.cylinder_rings: "aligned"`를 알려 줍니다.
  - z 방향으로 이동하는 구리관(r 30–40 mm, 셀 10 mm)은 기본값에서 거부되고, 이 키를 쓰면 받아들여집니다.
- 표피층이 두 셀보다 적으면 `mesh.element_size`에 `W-MOVING-SKIN-CELLS`, 받은 Péclet 수가 1을 넘으면 `accept_peclet`에
  `W-MOVING-PECLET`이 붙습니다.
- 절점을 공유하지 않고 다른 경계면 위에 놓인 경계면(공통 면에 몸마다 제 절점을 둔 메시로, 엔진은 n × H = 0인 틈으로
  봄)은 물리 항목에 엔진의 개수·영역·상자와 함께 `W-MOVING-COINCIDENT-FACES`를 답니다.
- 실행이 이 경고 가운데 무엇이든 인정 없이 내면 `run --strict`는 종료 코드 3으로 끝납니다(결과는 씀). 모든 종류와
  같습니다([진단](document_format.md#진단)). `physics.<n>.accept: {"W-MOVING-FLUX-WALL-EXIT": "<이유>"}`로
  인정합니다. `accept_peclet`은 Péclet 1을 넘는 풀이를 돌게 하는 스위치로 남고, 그 `W-MOVING-PECLET`도 다른 경고처럼
  `accept`로 인정합니다.
- 엔진 경고는 첫 단어로 코드에 대응합니다. 다른 문장의 경고는 물리 항목에 엔진 문장 그대로 `W-MOVING-ENGINE`이 되고,
  결과는 남습니다.

## 결과

`em.moving_conductor3d-result-v1`, 배치 `em-moving-conductor3d-p1-tet-v1`, `summary.json`, `fields.npz`, `model.json`,
`log.txt`로 저장합니다.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m | 메시 |
| `relative_permeability`, `electrical_conductivity` | (T,) | 1, S/m | |
| `magnetic_flux_density`, `magnetic_field` | (T, 3) | T, A/m | 사면체마다; H = B/(μ0 μr) |
| `current_density` | (T, 3) | A/m² | 무게중심의 σ(E + v × B)(감은 코일 전류는 넣지 않음) |
| `velocity` | (T, 3) | m/s | 무게중심, 멈춘 곳은 0 |
| `joule_power_density` | (T,) | W/m³ | 무게중심의 \|J\|²/σ |
| `magnetic_peclet_number` | (T,) | 1 | μσ\|v\|h/2, h는 가장 빠른 꼭짓점 속도 방향의 사면체 길이 |

요약은 운동 항목마다 영역과 운동, `lorentz_force`(N), `lorentz_torque`(N m, 축 위 점 또는 이동이면 원점에 대해),
`lorentz_note`("J × B; not the total force when μr ≠ 1"), `loss`(W)를 주고, 모든 도체의 손실과 엔진의 `motion_info`를
그대로 담은 `motion` 블록(`peclet_max`, `peclet_above_one`, `peclet_accepted`, `interface_flux`, `formulation`,
`flux_wall_exits`, `skin_cells`, `wall_image`)을 줍니다. 경고가 나든 안 나든 이 값과 `warnings`(코드)가 기록됩니다. 실행
줄과 `log.txt`는 실행마다 힘과 토크를 "Lorentz force (J × B; not the total force when μr ≠ 1)"로 찍습니다.

**들림은 잰 모든 경우에서 작게 나오며, 경고가 있든 없든 그렇습니다.** 움직이는 판에 수직인 힘 성분(`lorentz_force`의
들림)은 5 mm 셀로 코일 아래 판에서 정확한 판보다 13–22 % 작았습니다: 8 m/s에서 −13.3 %(Péclet 0.025, 표피 셀 11.8),
σ = 4 MS/m의 8 m/s에서 −21.9 %(Péclet 0.10, 5.9셀), 120 m/s에서 −21.4 %, 223 m/s에서 −18.1 %. 이에 대한 경고는 없습니다.
끌림은 낮은 속도에서 5 % 안이었습니다. 들림을 실행의 정확도로 읽지 마십시오. 등록한 연구(틈을 1, 2, 4층으로; 벽을 세 배 멀리; 판을 두 배 넓게)는 규칙을 찾지
못했습니다. 8 m/s에서 들림은 끌림의 3 %뿐인데, 구조 5 mm 메시에서는 무엇을 바꾸든 들림의 부호가 반대로 나왔고 끌림은 1 %
안이었습니다. 이동이 있는 실행마다 요약의 `normal_force_note`와 로그 한 줄이 이를 적습니다. 연구 뒤(*사후*) 대각선을 뒤집거나 번갈아 두어도 들림은 부호가
반대로 남았고(−217 %, −215 %) 끌림은 7 %까지 움직였습니다. 즉 뒤집으면 반대가 되는 치우침이 아닙니다. 이 종류가 만드는
메시(meshine.extrude)만 들림의 부호를 맞혔으니, 직접 만든 구조 메시보다 그것을 쓰십시오. 무게중심 필드는
얇은 표피층에서 거칩니다: 구의 L0 메시에서 이들로 구한 ∫\|J\|²/σ는 J를 정확히 적분하는(사면체마다 네 점) 엔진의 손실보다
6.9 % 작습니다.

## 검증

`tests/simcase/test_em_moving_conductor3d.py`에는 구현 전에(2026-12-23) 등록한 점검 중 충족한 것이 있습니다. 기준은
맹검이었습니다(probe 없음). 메시: 구는 40, 28.3, 20 mm(사면체 19,095, 50,710, 136,325), 판은 5, 3.54, 2.5 mm(39,936,
129,024, 319,488). Linux, 스레드 하나로 잼:

| 점검 | 경우 | 기준 | 측정 | 판정 |
|---|---|---|---|---|
| K1 | 예제마다 시험이 직접 만든 galerkin 호출(자체 권선 장, 벽 퍼텐셜, 벽, 운동)과 비교, 다시 읽은 메시에서도 | SHA-256 같음 | 같음 | 충족 |
| K2 | 손실 대 −F · v(판)와 −T · Ω(구) | ≤ 1e-10 | 2.9e-15, 8.4e-16 | 충족 |
| K3 | 정지: 같은 메시의 `em.magnetostatics3d`와 판, 균일 1 mT와 구 | B ≤ 1e-10 | 4.0e-14, 2.4e-13 | 충족 |
| K4 | 구 손실 대 ω = Ω인 선형 교류 장 속 구의 닫힌 해 손실의 두 배(회전 장은 직교하는 두 선형 장) | L2에서 ≤ 2e-2, 감소 | −0.61, −1.18, −0.12 % | 값 충족; **등록·미충족: 감소하지 않음** |
| K5 | 판의 끌림 대 움직이는 판의 해(무한 판; 권선은 16 × 16 고리) | L2에서 ≤ 5e-2, 감소 | +4.56, −2.29 %; L2 못 돌림 | **등록·미충족**(L2는 실행에 있던 15 GiB보다 메모리가 더 필요) |
| K5t | 판 길이와 상자를 모두 1.5배로 한 판의 끌림, L1 | ≤ 1e-2 | L1에서 못 돌림(메모리 부족); 결과 뒤 L0에서 +0.65 % | **등록·미충족**(못 돌림) |
| K6 | 경고와 `motion` 블록: (a) `accept_peclet`과 Pe ≈ 1.3, (b) 출구 면의 자속 벽, (c) μr 50, 벽 2a의 구, (d) 두 셀 미만의 표피층, 그리고 예제들 | 등록한 코드 그대로; `motion` 숫자마다 엔진과 같음; `accept_peclet` 없는 (a)는 거부 | (b), (d)와 거부는 등록대로; 숫자 같음; (a)에 W-MOVING-SKIN-CELLS(1.67 셀)도 붙음; (c)는 거부(Pe 7.8); 판정 때 예제에는 경고가 없었고, 나중에 더한 W-MOVING-RESOLUTION 뒤로 구 예제에 인정한 경고 하나가 붙음(40 mm에서 표피 셀 3.8) | (a)와 (c) **등록·미충족**; 예제 부분은 **등록, 문자 그대로는 미충족**: 인정한 경고 하나 |
| K7 | 예제를 mm 대신 m로, 회전을 deg/s로 | ≤ 1e-10 | 0 | 충족 |
| K8 | 거부: 값·이름 16개; 엔진의 것: 도는 판, 멈춘 도체 위의 판(면 공유) | 코드와 경로 | 돌린 것 모두 | 돌린 것 충족; **등록·미충족**: 경계가 자른 반 원기둥과 변으로만 닿는 접촉은 만들지 못함(문서 경로가 만들지 않음; 엔진 자체 시험이 둘 다 거부) |
| K9 | `explain`, `fix`, 저장 파일, 로런츠 이름과 줄 | 충족 | 충족 | 충족 |
| K11 | 두 번 이른 자속 벽; 한 면의 두 이름; 겹치는 운동; 이름 없는 영역의 사면체; 이름 없는 경계면 | 거부, 합집합 한 번, 거부, 거부, 자연 조건 | 등록대로 | 충족 |
| K12 | 모르는 문장의 엔진 경고 | 문장 그대로 `W-MOVING-ENGINE` 하나, 배열 그대로 | 등록대로 | 충족 |

a/δ = 0.5의 K4는 가장 고운 메시가 0.12 %인데도 오차가 단조롭지 않습니다(−0.61, −1.18, 그다음 −0.12 %). 원인은 살펴보지
않았습니다. K5의 오차도 L0에서 L1로 가며 부호가 바뀝니다. K6에서 (a)의 400 m/s는 운동 층도 두 셀 아래로 얇게 하고,
(c)는 μr이 Péclet 수에 들어간다는 점을 모른 채 등록했습니다: μr = 50에서 구의 Péclet 수는 L0에서 7.8입니다. 결과를 본 뒤
`accept_peclet`으로 돌리면 (c)에는 `W-MOVING-PECLET`, `W-MOVING-WALL-IMAGE`(0.23), `W-MOVING-SKIN-CELLS`,
`W-MOVING-LORENTZ-ONLY`가 붙습니다.

종류에 결함 일곱 개를 넣었습니다(K10):

| 주입 | 등록한 기준 | 결과 |
|---|---|---|
| J1 축 위 점을 mm에서 바꾸지 않음 | K4가 10 % 이상 틀림 | **등록·미충족: 못 잡음**; 예제의 축 위 점이 원점 |
| J2 deg/s의 각속도를 rad/s로 넘김 | K4와 K7 실패 | K7이 잡음(deg/s 문서가 거부, Pe 9.3); K4 문서는 rad/s |
| J3 요약에서 `motion` 블록을 뺌 | K6 실패 | 잡음 |
| J4 `accept_peclet` 기본값을 참으로 | K6 (a)의 거부 실패 | 잡음 |
| J5 `current_density`에서 속도를 0으로 | 손실이 K2와 10 % 이상 차이 | 잡음(−18 %, 결함 없이 −6.9 %) |
| J6 두 번 이른 자속 벽을 그대로 둠 | K11 실패 | 잡음 |
| J7 이름 없는 영역의 사면체를 σ = 0으로 | K11 실패 | 잡음 |

새 시험은 기본 선택에서 57 s(스레드 하나) 걸립니다. 메시를 되풀이하는 세 개는 slow로 표시했습니다.

## 한계

- **포화를 넘은 철.** `relative_permeability`를 100 이상의 상수로 준 물체가 부피의 1 % 이상에서 2 T를 넘으면 `W-SATURATION`을 냅니다([한계의 근거](em_magnetostatics2d.md#포화를-넘은-철)).
  이 형식은 B-H 곡선을 받지 않습니다. 경고가 그 자기장에 맞는 [상수를 찾는 법](em_magnetic3d.md#b-h-곡선)을 알립니다.
- 정상 상태 운동만: 시간 조화나 과도 운동 없음; 직류 코일이나 균일한 거는 자기장 중 하나씩; 전압 구동 도체 없음.
- 선형 재료; 포화 철심 없음. 영구 자석 입력 없음: 자석은 등가 전류 curl M이며, 이 종류는 그것을 만들지 않습니다(엔진은
  그 영역에 σ = 0인 감은 코일로 받음).
- μr ≠ 1인 움직이는 도체는 엔진이 좁은 범위에서만 검증했습니다(μr 50까지, 도는 구, 동심 구 자속 벽). 힘과 토크는 로런츠
  부분뿐입니다.
- 미끄럼 접촉 없음: 움직이는 몸은 공기로 다른 모든 도체와 떨어져 있어야 합니다.
- `layers` 경로와, 배경에 구만 있는 구성 요소에는 요소 크기 하나; 직접 풀이의 메모리가 메시를 제한합니다(판의 사면체 319,488개
  메시는 15 GiB에 들어가지 않았음).
- **빠른 운동.** 가장 큰 요소 Péclet 수가 0.25를 넘거나 운동 표피층에 셀이 4개보다 적으면 `mesh.element_size`에
  `W-MOVING-RESOLUTION`이 붙습니다. 코일 아래 판(5 mm)에서 끌림은 Péclet 0.38(120 m/s)에서 +10.8 %, 0.70(223 m/s, 표피 셀
  2.24)에서 +21.5 %였고 0.025(8 m/s)에서는 +4.6 %였습니다. 이 경고는 문턱이지 한계가 아닙니다: σ = 4 MS/m, 8 m/s(Péclet
  0.10, 5.9셀)에서 끌림이 +5.0 %였지만 경고가 없었습니다. 도는 구는 전체를 40 mm로 하면 표피 셀이 3.8이라
  이 경고가 붙습니다. 그 메시에서 손실은 닫힌 해와 0.61 %, 예제의 메시에서는 0.14 % 다릅니다.
- **회전축 방향의 외부 자기장은 거짓 손실을 냅니다.** 이때 v × B는 전하가 상쇄하는 기울기라 회전체에 전류를 흘리지
  않지만, 조각마다 선형인 퍼텐셜은 축에서 멀수록 커지는 그 기울기를 따라가지 못합니다. 예제의 구는 이런 장에서
  40 mm 메시에서 2.4e-5 W, 28.3 mm에서 1.3e-5 W를 잃습니다. 같은 세기의 가로 장에서 잃는 1.13e-4 W의 22 %, 11 %이고,
  대략 h²로 줄어듭니다. 거짓 손실은 축 방향 장의 제곱으로 커지고 축에 대한 토크도 함께 커집니다. 실행은 이 값을
  메시와, 풀이에서 나온 몸 안의 축 방향 자기장(비투자율이 큰 구에서는 외부 자기장의 세 배까지)에서 계산해, 몸의 나머지 손실의 5 %를 넘으면 `physics.<n>.motion.<entry>`에 `W-MOVING-AXIAL-FIELD`를 붙입니다.
  `applied_flux_density`에서 축 방향 성분을 빼십시오. 손실도 축에 대한 토크도 바뀌지 않습니다. 균일한 외부 자기장만
  판정하며, 코일 자기장의 축 방향 성분은 판정하지 않습니다.
- **힘·토크·손실은 메시한 몸의 것입니다.** 대칭면에서 자른 반쪽 모형은 반쪽의 힘·토크·손실을 보고합니다(출력에
  적힘). 장과 운동이 그 면에 대칭일 때만 직접 두 배로 하십시오.
- Studio는 이 종류를 변 170,000개까지 돌리며 키는 고치지 않습니다([Studio](studio_3d.md#움직이는-도체)).
