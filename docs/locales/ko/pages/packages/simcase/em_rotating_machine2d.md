# 2D 회전기(`em.rotating_machine2d`, `em.rotating_machine_static2d`)

[English](../../../../../packages/simcase/em_rotating_machine2d.md) | **한국어**

[문서 홈](../../index.md)

두 형식은 회전자가 도는 평면 기계를 축 방향 길이에 걸쳐 P1 삼각형에서
[`galerkin.rotating_machine`](../galerkin/rotating_machine.md)으로 풉니다.

- `em.rotating_machine2d`는 회전자를 시간에 따라 돌리며, 시각마다 토크, 권선마다 쇄교 자속·전류·전압, 손실, 에너지를
  돌려줍니다.
- `em.rotating_machine_static2d`는 회전자 각도를 정자기로 훑으며, 전류가 없으면 코깅 토크를 돌려줍니다.

기하는 버전 1 구성 요소가 아니라 `machine` 블록입니다. 동심 층으로 된 회전자 원판과 고정자 고리이고, 층마다 각도로
이름 붙은 섹터(슬롯, 코일 변, 자석 극)로 나눌 수 있습니다. 둘은 양쪽에 같은 수의 절점이 있는 미끄럼 원에서 만납니다.
Studio의 [2D 자기](workspace.md#2d-자기) 페이지가 두 형식을 열고 값을 고쳐 실행합니다.

```python
from simcase import Document, run

machine = run(Document.load("examples/simcase/machine_slotless_4pole.json"))
machine.torque                     # (K + 1,) N m, 반시계 방향이 양수(Arkkio 띠 공식)
machine.arrays()["induced_voltage"]  # (K + 1, 권선) V, 역기전력 dλ/dt
cogging = run(Document.load("examples/simcase/machine_cogging_12s8p.json"))
cogging.torque                     # (9,) N m, 코깅 주기 15° 한 번
```

[`machine_slotless_4pole.json`](../../../../../../examples/simcase/machine_slotless_4pole.json)은 무슬롯 4극 기계(회전자
철심, 반지름 방향 사인 자석, 변 4개의 권선 띠, 요크; N = 96)로, 9000 deg/s로 한 단계에 한 피치씩 전기 주기 한 번을
돕니다. 역기전력 최댓값은 3.22 V입니다.
[`machine_cogging_12s8p.json`](../../../../../../examples/simcase/machine_cogging_12s8p.json)은 슬롯 12개와 표면 극
8개(N = 192)를 코깅 주기 한 번에 걸쳐 훑습니다. 코깅 토크 최댓값은 0.273 N m이고, 대칭이 요구하는 대로 0°, 7.5°, 15°에서
0입니다. 최댓값은 약 0.271 N m으로 수렴합니다([메시 수렴](#코깅-토크의-메시-수렴)).
**이 예제의 답은 두 번 바뀌었습니다.** 2026-12-24 전에는 반지름 분할이 지금의 4분의 1이라 0.322 N m으로 19 % 컸고,
2026-12-23 전에는 이 페이지가 0.730 N m이라고 했는데 틀린 값이었습니다([칸의 대각선](#칸의-대각선)).

## machine 블록

```json
"geometry": {"machine": {
  "version": 1, "length_unit": "mm", "angular_divisions": 96, "axial_length": "50 mm",
  "rotor":  {"layers": [{"name": "rotor_iron", "outer_radius": 20, "radial_divisions": 8, "material": "iron"},
                        {"name": "magnet", "outer_radius": 24, "radial_divisions": 4, "material": "ndfeb"},
                        {"name": "rotor_gap", "outer_radius": 25, "radial_divisions": 2, "material": "air"}]},
  "stator": {"inner_radius": 25, "layers": [
     {"name": "stator_gap", "outer_radius": 26, "radial_divisions": 2, "material": "air"},
     {"name": "band", "outer_radius": 30, "radial_divisions": 4, "material": "air",
      "sectors": [{"name": "side", "centre": "0 deg", "width": "30 deg", "material": "coil",
                   "repeat": {"count": 4, "step": "90 deg"}}]},
     {"name": "yoke", "outer_radius": 40, "radial_divisions": 5, "material": "iron"}]}
}}
```

- **반지름.** 회전자의 마지막 바깥 반지름이 미끄럼 원이고 고정자의 `inner_radius`와 같습니다. 반지름은 엄격히
  커지며, `length_unit` 단위의 맨 숫자입니다.
- **분할.** `angular_divisions` N(12 이상, `cell_diagonals`가 `"one_direction"`이 아니면 짝수)은 모든 고리의 절점
  수입니다. `radial_divisions`는 층마다 줍니다.
- **칸의 대각선.** `cell_diagonals`는 고리 사이의 사각형을 삼각형으로 자르는 방식입니다: `"alternating"`(기본값) 또는
  `"one_direction"`. [아래](#칸의-대각선)를 보세요.
- **미끄럼 원의 공기.** 미끄럼 원에 닿는 층은 양쪽 모두 공기입니다: 섹터 없음, μr = 1, σ = 0(엔진의 규칙).
- **섹터.** 섹터는 중심 각도가 `centre ± width/2` 안에 있는 요소를 가집니다. 나머지 요소는 `remainder`(기본: 층
  이름)를 가집니다. 섹터가 고리를 다 채우면 나머지가 없어 거부하므로,
  하나를 뺀 섹터만 적고 마지막 하나는 `remainder`의 이름으로 적습니다.
- **반복.** `repeat: {count, step, alternate}`는 `<name>0`, `<name>1`, … 사본을 만들고, `alternate`이면 자석 사본의
  부호가 번갈아 바뀝니다.
- **영역 이름.** 회전자와 고정자 전체에서 고유합니다.
- **메시.** galerkin의 `disk_mesh`(회전자)와 `layered_annulus_mesh`(고정자)를 같은 N으로 만들고, 요소마다 영역 이름을
  바꿉니다. `simcase.machine_meshes(doc)`가 메시를 돌려주고, `simcase.solve_rotating_machine2d(doc, meshes)`가 그
  메시에서 풉니다. 메시는 `geometry.machine`의 분할 수가 정하며, `mesh`의 키는 거부합니다(`E-KEY-UNKNOWN`).
- **원판 회전자만.** 구멍이 있는 회전자는 받지 않습니다.

### 칸의 대각선

`"alternating"`이면 이웃한 사각형을 서로 다른 대각선으로 자르고, 메시는 모든 절점선에 대해 자기 자신의 거울상이며, 다른 선에
대해서는 아닙니다.
`"one_direction"`이면 모두 같은 쪽으로 자릅니다. 그러면 메시에 방향성이 생겨, 대칭인 기계에는 없는 오프셋이 토크에
붙습니다. 성긴 코깅 기계 (m3), 곧 반지름 분할이 예제의 4분의 1인 것을 두 방식으로 푼 값(N m):

| `cell_diagonals` | 0° | 1.875° | 3.75° | 5.625° | 7.5° | 9.375° | 11.25° | 13.125° | 15° |
|---|---|---|---|---|---|---|---|---|---|
| `"one_direction"` | 0.424 | 0.629 | 0.730 | 0.634 | 0.370 | 0.116 | 0.068 | 0.224 | 0.424 |
| `"alternating"` | 0.000 | 0.189 | 0.322 | 0.257 | 0.000 | −0.257 | −0.322 | −0.189 | 0.000 |

- **2026-12-23 전의 문서**는 한 방향으로 풀렸습니다. 키가 없으면 이제 토크가 달라지고, `"cell_diagonals":
  "one_direction"`을 쓰면 예전 결과를 비트까지 그대로 줍니다.
- **홀수 N은 거부합니다**(번갈아 자를 때). 무늬가 원을 한 바퀴 돌아 맞물리지 않기 때문입니다. 수를 몰래 올리지 않습니다.
  회전자 각도와 속도는 피치 360/N의 정수배라서, N이 바뀌면 격자에서 벗어납니다.
- **정확한 0**(반올림까지)은 기계가 절점선에 대해 대칭일 때만 나옵니다. 그 밖의 기계에서는 정확한 상쇄를 주장하지 않습니다.
- **`W-SECTOR-ODD-CELLS`: 섹터나 두 섹터 사이의 틈이 홀수 칸일 때.** 그 한가운데가 절점선이 아니어서, 번갈아 자른 메시에서도
  대칭인 기계에 가짜 토크가 생깁니다. 성긴 코깅 기계의 자석을 35.625°(19칸, 중심 0.9375°), 슬롯을 13.125°(7칸, 중심
  15.9375°)로 바꾸면 0이어야 할 0°에서 0.080 N m, 최댓값 0.201 N m, 한 주기 평균 0.070 N m이 나옵니다. 공에너지로 구하면
  최댓값이 0.137 N m, 0°에서 −1e-5 N m입니다. 자석만, 또는 슬롯만 홀수여도 생깁니다. 경고는 그 층의 `sectors` 경로에서 `validate`와 결과에
  나오고, 요약의 `mesh`는 그 층들을 `odd_sector_layers`로 적습니다. 해결: `angular_divisions`를 두 배로 하면 모든 섹터가
  짝수 칸이 되고 0°의 토크가 0이 됩니다. 또는 정적 훑기의 공에너지를 쓰십시오.
- **장**은 조금만 달라지며 늘 더 가까워지지는 않습니다. N = 192 무슬롯 기계의 개방 회로 장은 닫힌 해와 7.1e-4 다르고,
  한 방향에서는 5.6e-4였습니다.

## physics 키

| 키 | 뜻 |
|---|---|
| `windings` | `{이름: {"sides": {영역: {"turn_count": N, "direction": "+z" \| "-z"}}, "current" \| "electric_potential", "resistance"}}`; 권선은 한쪽에만; 전압 구동 권선은 `resistance` > 0 필요; 구동은 상수 또는 사인·표 파형([`em.transient_eddy2d`](em_transient_eddy2d.md)와 같음) |
| `permanent_magnets` | `{영역 또는 반복 섹터: {"remanent_flux_density", "pattern": "radial" \| "parallel" \| "radial_sinusoid", "sign", "direction", "pole_pairs"}}`; 회복 투자율은 영역의 `relative_permeability`(필수) |
| `conductors` | `{영역: {"electric_field": E}}`, 고체 도체(전도성 영역)의 길이 방향 전기장(기본 0, 양끝 단락) |
| `rotor_speed` | 과도, 필수: rad/s, deg/s 또는 rpm; 연구 시각마다 각도는 `initial_rotor_angle + ω (t − t0)`이고 각각 피치 360/N의 정수배(1e-8 피치 안), 아니면 가장 가까운 허용 속도와 함께 거부 |
| `initial_rotor_angle`, `initial_state`, `time_integration` | 과도: 기본 0, `"rest"`(또는 `"magnetostatic"`), `"bdf2"`(또는 `"backward_euler"`) |
| `rotor_angles` | 정적, 필수: 태그 붙은 각도 배열, 각각 피치의 정수배; 최대 2001개 |
| `torque_band` | 필수: `[r_in, r_out]`, 공극의 절점 고리 둘(Arkkio 띠) |
| `prescribed_magnetic_vector_potential` | 필수: `{"outer": Wb/m}`, 고정자의 바깥 |

재료는 `relative_permeability`(실수, > 0; 기본 1)와 `electrical_conductivity`(기본 0)를 줍니다. 권선의 재료는 전도하지
않습니다. 연구는 태그 붙은 시각 배열(균일)의 공유 과도 연구이고, 훑기는 `{"type": "single"}`입니다.

## 회로

`physics.<n>.circuit`을 주면 `em.rotating_machine2d`의 권선을 집중 소자 회로에 잇고,
[`galerkin.circuit_rotating_machine`](../galerkin/circuit_rotating_machine.md)이 자기장과 회로를 함께 풉니다. 정류기를 단 발전기, 구형파로
전환하는 구동, 단락환에 저항이 있는 농형 회전자에 씁니다. 소자, 부호, 거부, 경고, 회로의 배열은
[`em.transient_eddy2d`](em_transient_eddy2d.md#회로)와 같습니다.

```json
"windings": {"a": {"sides": {...}, "nodes": ["x", "0"]}},
"initial_state": "magnetostatic",
"circuit": {"elements": {
  "r": {"element": "resistor", "nodes": ["x", "y"], "resistance": "1 Ohm"},
  "l": {"element": "inductor", "nodes": ["y", "0"], "inductance": "1 mH"}}}
```

- 권선은 모두 `current`, `electric_potential`, `resistance` 대신 `nodes`([양, 음])를 적습니다. 권선의 저항은 회로의 저항 소자로 적습니다. 전도 영역은
  `electric_field` 대신 `conductors: {region: {"nodes": [...]}}`를 적으면 회로에 들어가고, 나머지 전도 영역은 전과 같이 단락입니다.
- **시작.** `"magnetostatic"`은 어느 권선에도 전류가 없을 때 자석이 만드는 자기장, 곧 그때까지 단자가 열려 있던 기계입니다. (회로가 없으면 첫 시각의 구동
  전류도 들어갑니다.) `"rest"`에서는 자석의 자기장이 첫 걸음 안에 나타나므로 그 걸음의 전압과 전류는 걸음 길이를 따라가며, 이를 알리는 경고는 없습니다.
- **스위치.** 다른 길이 없는 전류는 스위치의 경로에서 `E-INTERRUPTED-CURRENT`로 거부합니다. 회전자가 돌면 0을 지나는 때 가까이에서 여는 스위치도 거부될 수
  있습니다. [끊긴 전류](../galerkin/circuit_rotating_machine.md#결과)를 보십시오.
- **걸음.** 맥동을 믿기 전에 커패시터와 권선의 주기 2π√(LC)를 걸음과 견주십시오.
- 배치는 `em-rotating-machine2d-circuit-p1-rotor-stator-v1`입니다. `induced_voltage`는 없습니다. 권선의 `electric_potential`이 dλ/dt입니다.
- `em.rotating_machine_static2d`는 회로를 거부하고, Studio는 회로가 있는 문서를 아직 돌리지 않습니다.

## 결과

회전자와 고정자는 하나의 절점·삼각형 집합이고 회전자가 먼저이며 회전자 자신의 좌표계에 있습니다(요약의 `mesh`가
`rotor_nodes`와 `rotor_triangles`를 줍니다). `fields.npz`에는 다음이 있습니다.

- 메시, `rotor_angle`, (과도) `time`;
- 시각이나 각도마다 절점별 `magnetic_vector_potential`과 삼각형별 `magnetic_flux_density`;
- `torque`, 권선마다 `flux_linkage`, `magnetic_energy`;
- 과도: 권선마다 `current`, `electric_potential`, `induced_voltage`와 `joule_power`;
- 정적: `magnetic_coenergy`.

요약은 권선마다 끝 값과 최대 크기, 끝 토크와 최대 크기, 토크 주석을 줍니다. **토크 정확도:** 토크는 엔진이 계산하는
Arkkio 띠 공식입니다. [칸의 대각선](#칸의-대각선)이 `"one_direction"`이면 엔진의 메시 방향 오프셋이 있고 세분하면
줄어들며([엔진의 검증](../galerkin/rotating_machine.md#검증) 참고), 토크 주석이 그렇게 말합니다. 쇄교 자속, 전압, 장에는
그런 오프셋이 없습니다. 대각선을 번갈아 두면, 절점선에 대해 대칭이고 섹터가 모두 짝수 칸인 기계에서는
오프셋이 없습니다. 그래도 슬롯이 있는 기계의 토크는 더 고운 메시라야 값이 자리 잡습니다. 각도 분할과 반지름 분할을
**모두** 늘리십시오([메시 수렴](#코깅-토크의-메시-수렴)). 정적 훑기에는 가짜 평균이 없는 두 번째 길이 있습니다. 전류가
일정할 때 토크는 `magnetic_coenergy`의 차를 `rotor_angle`(rad)의 차로 나눈 값입니다. 요약의 `mesh`에 `cell_diagonals`가
있습니다.

## 검증

`tests/simcase/test_em_rotating_machine2d.py`에 구현 전에 등록한 검사(2026-12-21; 수정안 A1, A2는 키 형식만
바꿈)가 있습니다. (m1)은 엔진의 SL 기계를 문서로 쓴 것입니다: N = 192, 50π rad/s, 한 단계에 한 피치, 전기 주기 한 번,
개방 회로, 정자기 상태에서 시작. (m2)는 자석 없이 멈춘 (m1)이고, 권선을 0.1 Ω을 거친 1 V로 구동합니다. (m3)은 반지름 분할이 4분의 1인 코깅
예제로, 2026-12-24 전에 배포한 것입니다. (m4)는 N = 96의 정적 (m1)이며 10 A로 각도 24개를 훑습니다. Linux에서 2026-12-21에 측정했고, 2026-12-23에
번갈아 둔 대각선으로 다시 측정했습니다. 기준은 바꾸지 않았습니다. C1–C3은 그날 더했으며, 기준은 같은 경우를 미리 재 본
뒤에 정했습니다:

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| M1 | `simcase.run`, 실행의 메시에서 `solve_rotating_machine2d`, 시험이 같은 숫자로 직접 만든 메시와 잔류 자화로 부른 엔진, (m1)–(m4); CLI가 저장한 배열 | 모든 배열의 SHA-256 같음 | 넷 모두 같음; CLI 같음 |
| M2 | (m1)의 t0 A를 SL 닫힌 해와 | 최대 절점 오차 / 최대 A ≤ 2e-3 | 7.14e-4(한 방향: 5.61e-4) |
| M3 | (m1)의 λ와 역기전력을 닫힌 해와(역기전력은 2번부터) | ≤ 2e-3; ≤ 5e-3 | 3.65e-4; 1.06e-3(최댓값 3.206 V) |
| M4 | (m2)의 전류를 (V/R)(1 − e^(−t/τ))와, L은 1 A 정적 훑기에서 | 1, 2, 5 τ에서 V/R의 1e-4 이하 | 3.84e-6, 2.82e-7, 1.55e-7(L = 2.13198e-5 H; 한 방향: 2.13107e-5 H) |
| M5 | (m3)의 0°와 15° 토크 | 최댓값의 1e-8 이하 | 1.4e-13 |
| M6 | 엔진이 받는 각도; 격자 밖 속도나 각도 | 비트까지 같음; 가장 가까운 허용값과 함께 `E-DOMAIN` | 같음; 거부 |
| M7 | 자석 패턴 셋과 번갈아 바뀌는 사본 | 비트까지 같음 | 같음 |
| M8 | 거부: 다른 미끄럼 반지름, 미끄럼 원의 공기 아닌 층, 커지지 않는 반지름, N < 12, 겹치는 섹터, 중복 영역 이름, 양쪽에 걸친 권선, R 없는 전압 권선, 회복 투자율 없는 자석, `rotor_speed`가 있는 정적 문서, 기계 형식의 `geometry.components`, 토크 띠 없음; 공극 고리 밖 띠(엔진의 말) | 코드와 경로 | 13개 모두 |
| M9 | N = 96의 (m1)을 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 비트까지 같음 | 같음 |
| C1 | (m3)의 0°, 7.5°, 15° 토크와 7.5°에 대한 홀대칭 | 최댓값의 1e-10 이하 | 8.7e-14; 7.6e-14 |
| C2 | N = 384의 (m3), 3.75°: 토크를 공에너지의 중심 차분과 | ≤ 1e-2 | 1e-4(0.28274 대 0.28272 N m) |
| C3 | 한 방향의 (m3)을 균일 메시의 엔진과 | 모든 배열의 SHA-256 같음 | 같음 |

### 코깅 토크의 메시 수렴

성긴 코깅 기계(반지름 분할이 예제의 4분의 1)의 각도·반지름 분할 수를 모두 1, 2, 4, 8배로 했습니다. 공에너지 열은 같은 장에서 얻는 두 번째 길로, 양쪽 한
피치(N = 192: 1.875°, N = 384: 0.9375°, N = 768: 0.46875°, N = 1536: 0.234375°)에 걸친 공에너지의 중심 차분입니다. 토크
공식을 확인할 뿐 장을 확인하지는 않습니다.

| N | 3.75°의 토크 | 공에너지 차분 | 0.271과의 차이 |
|---|---|---|---|
| 192(2026-12-24 전의 예제) | 0.3223 | 0.3211 | +19 % |
| 384 | 0.2827 | 0.2827 | +4 % |
| 768 | 0.2734 | 0.2736 | +0.9 % |
| 1536 | 0.2717 | 0.2719 | +0.3 % |

변화가 0.040, 0.009, 0.002 N m이므로 극한은 약 0.271 N m입니다. 마지막 자리는 외삽입니다. N = 768과 1536에서 시험한 각도
가운데 가장 큰 값도 3.75°의 값입니다. 한 방향에서는 N = 192, 384, 768에서 최댓값이 0.730, 0.431, 0.327 N m이었습니다. 이
값을 외부 도구로 확인한 적은 없습니다.
예제는 N = 192에 첫 행의 네 배인 반지름 분할을 씁니다. 0.2734 N m으로 +0.9 %이고 0.5초쯤 걸립니다.

**두 방향을 모두 세분하십시오.** 각도 분할만 4배, 8배로 하면 최댓값이 0.331, 0.332 N m으로 가는데, 22 % 큰 틀린
극한입니다. 층의 두께가 요소 하나에서 넷 그대로이기 때문입니다.

`tests/simcase/test_em_rotating_machine2d_circuit.py`는 회로의 확인을 담습니다. 코드보다 먼저 등록했고(2026-12-23), Linux에서 OpenBLAS 커널 둘로 쟀습니다.

| 확인 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| D6 | R과 L에 건 발전기, 6펄스 정류기, 단락환으로 이은 회전자 막대 둘을, 메시와 소자를 따로 만들어 부른 엔진과 비교 | 모든 배열의 SHA-256이 같음 | 셋 다 같음 |
| D7 | 회로가 없는 문서, 바꾸기 전과 후 | 바이트까지 같음 | 같음 |
| P3 | 전원과 저항의 회로와 권선의 `electric_potential`·`resistance`, 자석과 회전 포함, 같은 시작 상태 | 전류와 토크 ≤ 1e-10 | 1.1e-13 |
| P4 | 1 Ω에 건 슬롯 없는 발전기의 둘째 주기 전류 진폭과 닫힌 식의 위상자, N = 192(맹검이 아님) | ≤ 5e-3 | 1.06e-3 |
| P5 | 흡수 전력의 합 | 가장 큰 전력의 1e-10 이하 | 7.7e-16 |
| X3 | 길 없는 차단; 떨리는 다이오드 | 소자의 경로에서 해당 코드 | 충족 |
| R3 | 거부 아홉 | 코드와 경로, 메시 전 | 충족 |

## 한계

- 선형 재료만; 피치의 정수배 각도만(피치 사이 보간 없음); 원판 회전자; P1 삼각형.
- 슬롯이 있는 기계의 토크 최댓값은 메시에 따라 달라집니다([위](#코깅-토크의-메시-수렴)). 여기서는 토크 값을 닫힌 해와
  확인하지 않습니다. 대각선이 `"one_direction"`이면 메시 방향 오프셋도 있습니다.
- 고체 도체의 와전류 밀도는 결과 배열이 아닙니다(엔진은 손실을 돌려줍니다).
