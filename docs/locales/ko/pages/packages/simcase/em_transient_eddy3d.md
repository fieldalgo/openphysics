# 3D 과도 와전류(`em.transient_eddy3d`)

[English](../../../../../packages/simcase/em_transient_eddy3d.md) | **한국어**

[문서 홈](../../index.md)

`em.transient_eddy3d`는 `3d` 구성 요소 하나에서 와전류를 정지 상태부터 시간 영역으로, 선형 재료나 포화 철심
([포화 철심](#포화-철심))에서 풉니다. 연구의 균일한 시각에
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
두 문서 모두 `pip install "openphysics[cad]"`로 설치하는 3D 메셔 `meshloom`이 필요합니다([필요한 형상](../../capabilities.md#meshloom이-필요한-3d-형상)).

## 키

| 키 | 뜻 |
|---|---|
| `physics.<n>.coils` | 다발 솔레노이드 `{이름: 코일}`. [`em.eddy_current3d`](em_magnetic3d.md#키)의 기하 키(`type`, `center`, `inner_radius`, `outer_radius`, `zmin`, `zmax`, `turns`)와 구동 하나: `"current"`(A), 또는 `"voltage"`(V)와 `"resistance"`(Ω, > 0, 이때 필수) |
| `physics.<n>.conductors` | 고체 도체 `{이름: {"region": r, "terminals": [유입, 유출], "current": I}}`, 또는 단자 사이의 `"voltage": V` |
| `physics.<n>.flux_walls` | n × A = 0인 경계 이름. 도체가 있으면 필수(단자가 그 위에 있음). 나머지 바깥 면은 자연 조건(n × H = 0) |
| `physics.<n>.time_integration` | `"bdf2"`(기본) 또는 `"backward_euler"` |
| `physics.<n>.backward_euler_steps` | BDF2를 시작하기 전의 후진 Euler 걸음 수, 1(기본)부터 걸음 수까지의 정수. 정지 상태의 전류 계단에는 2(아래 `W-CURRENT-STEP`) |
| `physics.<n>.accept` | `{코드: "이유"}`: `W-CURRENT-STEP`, `W-TIME-STEP`, `W-SKIN-DEPTH`, `W-SATURATION`을 인정하며, 그러면 `simcase run --strict`가 통과시킵니다 |
| `materials.<m>.electrical_conductivity` | S/m, ≥ 0, 상수; 없으면 0 S/m. 코일 영역에는 없음 |
| `materials.<m>.relative_permeability` | 실수, > 0; 없으면 1 |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, 균일 간격([반올림까지](../galerkin/transient_eddy_current.md#시간-격자)), 시각 최대 20,001개 |
| `materials.<m>.bh_model` | 포화 철심: `{"type": "frohlich", "initial_relative_permeability", "saturation_flux_density"}` 또는 `{"type": "table", "magnetic_flux_density", "magnetic_field"}`, [`em.magnetostatics3d`](em_magnetic3d.md#b-h-곡선)와 같음. 그 재료는 `relative_permeability`를 받지 않으며, 전도할 수 있음 |
| `mesh.element_size` | 필수. 특징의 `element_size`가 그 영역을 세분 |

구동은 `em.transient_eddy2d`와 같습니다: 상수(첫 걸음부터 작용), `{"waveform": "sine", "amplitude", "frequency",
"phase"}`(진폭 · sin(2πft + 위상)) 또는 `{"waveform": "table", "time": {"unit": "ms", "values": [...]}, "values": {"unit": "A", "values": [...]}}`(구간 선형, 양 끝에서
유지). 포트마다 구동을 꼭 하나 적습니다. 포트는 1–8개이고, 도체가 먼저, 다음 코일이며, 각각 문서 순서입니다.

이름으로 거부: `frequency`(주파수 하나는 `em.eddy_current3d`), `remanent_flux_density`(영구 자석 없음),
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
- 과도가 아닌 연구;
- `relative_permeability`와 함께 준 `bh_model`, 모르는 곡선 종류, 빠진 곡선 키, 엔진이 거부하는 표(`em.magnetostatics3d`의
  확인과 문구);
- 1보다 작거나 걸음 수보다 큰 `backward_euler_steps`(분수나 참·거짓은 다른 개수처럼 거부).

메시 뒤, 풀이 전:
- 자속벽 위에 있지 않은 단자;
- 끝이 메시 변을 자르거나, 전류가 없거나, 전도 사면체를 지나는 코일;
- 시계열이 2 GiB를 넘는 실행. E개 변과 T개 사면체에 대해 8 (K + 1)(3E + 6T) 바이트이며, 메시지는 두 수를 적고 연구 시각을
  줄이거나 메시를 거칠게 하라고 합니다.

`simcase.solve_transient_eddy3d(document, mesh)`는 `build_thermal3d_mesh`의 메시(또는 `mesh3d_from_arrays`로 다시 읽은
메시)에서 풀고, 메시 시간 없이 `run`의 결과와 비트 단위로 같습니다.

**셀과 표피 깊이.** 모든 구동이 사인이면, 가장 높은 주파수의 표피 깊이에 비해 너무 큰 셀을 `W-SKIN-DEPTH`가 알립니다([규칙](../galerkin/wave_cells.md#표피-깊이)).
다른 구동은 판단하지 않습니다. `accept`는 이 코드도 받습니다.

## 시간 간격이 충분히 짧은가?

정현 구동에서 정착한 해는 iω 자리에 시간 적분의 기호를 넣은 조화 문제의 해입니다. θ = 2π / (주기당 걸음 수)이면, 코일 속 둥근 막대에서
`bdf2`의 손실은 많아야 2θ²/3 크고 `backward_euler`의 전압은 θ/2까지 틀립니다. 전류로 구동하는 도선 하나의 전압은 각각 θ²/3, θ/2까지
틀립니다. 정현 **전압**으로 구동하면 전류도 틀립니다. 그래서 `backward_euler`에서는 금속의 손실이 0.84θ까지 틀리며, 금속이 구동하는 도선
하나뿐이면 θ/2까지입니다. 어느 구동에서든 이 값이 0.05를 넘으면 실행이 `W-TIME-STEP`으로 경고하고(`study.time` 경로, `--strict`는 3으로 끝나고
`physics.<name>.accept`로 확인) 필요한 걸음 수를 말합니다. 주기당 `bdf2`는 23걸음, `backward_euler`는 전류 63걸음, 전압 106걸음입니다. 표본에 맞춘 상수는 없습니다.
다른 구동과 `circuit`의 전원, 정지 상태에서 출발한 처음 몇 주기는 판정하지 않습니다.

| 새 문서 60개로 판정(주기당 8–100걸음, 같은 메시를 240걸음으로 푼 것과 견줌) | 문턱 | 측정 |
|---|---|---|
| 마지막 주기의 손실이나 전압이 0.05 넘게 틀렸는데 경고 없음 | 없음 | 32개 중 0(가장 큰 오차 0.33) |
| 둘 다 0.01 안인데 경고 | 5 % 이하 | 14개 중 0 |
| 경고한 35개를 말한 걸음 수로 다시 풂 | 경고 없고 0.05 이하 | 모두, 가장 큰 것은 0.0497 |

이 규칙의 앞 형태는 도선의 전압을 도선 안의 몫으로만 세어, 따로 뽑은 문서 60개에서 28개 중 4개를 놓쳤습니다(**등록했으나 미충족**). 표는 고친
규칙을 새 문서로 판정한 것입니다.

그 문서들은 모두 전류로 구동했습니다. 전압으로 구동하는 새 문서 60개(주기당 10–170걸음)를 전체 손실, 금속의 손실, 전류 가운데 가장 틀린 것으로
판정하니, 틀린 31개 중 조용한 것은 0(가장 큰 오차 0.28), 맞은 9개 중 경고는 0이고, 경고한 41개는 말한 걸음 수에서 많아야 0.046 틀렸습니다.
63걸음과 106걸음 사이에서 0.05 넘게 틀린 문서는 이 가운데 없었습니다. `transient_eddy3d_rod_step.json`의 막대가 그런 예입니다. 8 kHz, 0.8 mΩ에서
손실이 63걸음에 7.2 %, 106걸음에 4.4 % 작습니다.

독립된 검토에서 다른 선형 문서 150개를 풀어 보니 틀린 42개 중 조용한 것은 0이고, 맞은 53개 중 9개에 경고가 났습니다(5 % 이하: **등록했으나 미충족**).
규칙이 위쪽 한계라서, 표피 깊이에 비해 얇은 도선이나 저항이 큰 회로처럼 저항만으로 답이 정해지면 실제 오차는 더 작습니다. 그럴 때는 `accept`하십시오.

**전도하는 포화 철**에서는 자속이 뒤집힐 때 손실이 짧은 펄스로 몰려 위의 걸음 수로는 모자랍니다. 주기당 23–93걸음에서 손실이 말없이 0.10–0.70 틀렸습니다. 전도하는
재료에 `bh_model`이 있으면 실행은 마지막 주기의 전류 밀도를 고조파로 나누어, 고조파마다 제 θ로 손실의 오차를 세고, 손실의 0.1을 넘게 믿기 어려우면
경고합니다.

```text
k에 대한 합 P_k min(2 theta_k^2 / 3 또는 theta_k / 2, 1) / P_k의 합 > 0.1,   theta_k = 2 pi k / (주기당 걸음 수)
```

이 값은 실제 오차의 2–5배라서 걸음 수를 말하지는 않습니다. 걸음을 두 배로 늘려 손실을 견주고, 같아질 때까지 되풀이하십시오. 주기당 수백 걸음이 필요할 수 있습니다.

| 새 문서 24개(코일 속의 전도하는 철 막대, 주기당 8–300걸음)를 `bdf2` 480걸음과 견줌 | 문턱 | 측정 |
|---|---|---|
| 손실이나 전압이 0.05 넘게 틀렸는데 경고 없음 | 없음 | 21개 중 0(가장 큰 오차 0.87) |
| 둘 다 0.01 안인데 경고 | 5 % 이하 | 판정 불가: 24개 중 0.01 안인 것이 없음 |

틀린 것 중 9개는 선형 규칙이 말하는 것보다 걸음이 많았습니다. 240걸음과 480걸음의 손실이 많게는 0.09 다르므로, 여기서 0.05 근처의 오차는 확실하지 않습니다.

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
| `joule_power`, `magnetic_energy` | (K + 1,) | W, J | 손실 ∫σ\|E\|²에 코일 저항의 R I²를 더한 값, ½ ∫ν\|B\|² |

요약은 포트마다 구동, 마지막 시각의 전류·전압과 가장 큰 크기, 마지막 시각의 손실·에너지와 가장 큰 손실,
`source_work_at_end`(엔진의 `source_work`: 정지 상태부터 원천이 한 일), `relative_energy_balance`(손실을 시간 사다리꼴로 잰
(원천의 일 − W(T) − ∫P dt) / 실행 중 |원천의 일|의 최대, 원천의 일이 내내 0이면 null)를 줍니다.
`magnetic_field()`는 B / (μ0 μr)이고, 포화 철심에서는 곡선의 H(|B|)입니다.

## 회로

`physics.<n>.circuit`을 주면 코일과 도체를 집중 소자 회로에 잇고,
[`galerkin.circuit_eddy_current3d`](../galerkin/circuit_eddy_current_3d.md)가 자기장과 회로를 함께 풉니다. 소자, 부호, 거부, 경고, 회로의
배열은 [2D 종류](em_transient_eddy2d.md#회로)와 같습니다.

```json
"coils": {"solenoid": {"type": "solenoid", ..., "turns": 1, "nodes": ["b", "0"]}},
"circuit": {"elements": {
  "bank": {"element": "capacitor", "nodes": ["a", "0"], "capacitance": "100 uF", "electric_potential": "10 V"},
  "wire": {"element": "resistor", "nodes": ["a", "b"], "resistance": "1 mOhm"}}}
```

- 코일과 도체는 `current`, `voltage`, `resistance` 대신 `nodes`([양, 음])를 적습니다. 양의 전류는 도체의 첫째 단자로 들어가고, 솔레노이드에서는 +z를
  축으로 돕니다. 포트가 아닌 전도 영역에는 전과 같이 와전류가 흐릅니다.
- 재료는 선형입니다. `bh_model`은 거부하고, `backward_euler_steps`도 거부합니다(BDF2는 늘 한 걸음 뒤에 시작합니다).
- 배치는 `em-transient-eddy3d-circuit-p1-tet-v1`입니다. `joule_power`는 전도체의 손실만이고, 권선의 저항은 자기 전력을 가진 소자입니다. 요약에서는
  `circuit`이 `source_work_at_end`와 `relative_energy_balance`를 대신합니다.
- 풀이는 희소 분해 둘을 간직합니다. 변 56,058개에 2.6 GB, 109,228개에 11.2 GB입니다([비용](../galerkin/circuit_eddy_current_3d.md#비용)). 시계열의
  2 GiB 한도는 회로의 배열도 셉니다.

## 포화 철심

**곡선 없는 철.** `relative_permeability`를 100 이상의 상수로 준 영역이 어느 시각에든 부피의 1 % 이상에서 2 T를 넘으면 그 시각과 함께 `W-SATURATION`을 냅니다
([한계의 근거](em_magnetostatics2d.md#포화를-넘은-철)). 돌입 전류는 포화가 정합니다. 아래 예제는 곡선으로 20 A이지만, 상수 1000으로는 14 T에서 5.4 A입니다.

`bh_model`이 있는 재료는 영역마다 엔진의 [포화 철심](../galerkin/transient_eddy_current_3d.md#포화-철심)에
`magnetic_material`로 넘어갑니다. 걸음마다 일관 접선의 Newton 풀이입니다. 어느 포트로도 구동할 수 있고, 철은 전도할 수
있습니다. Newton이 멈춘 걸음(반복 안에 허용 오차에 닿지 않거나, 잔차가 유한하지 않거나, 선 탐색이 감소를 찾지 못함)은
`physics.<entry>`에서 `E-SOLVE-STOPPED`로 거부되며, 엔진의 말(걸음과 그 시각)과 다음 단계 하나를 담습니다: 그 시각 둘레에
해석 시간을 더 두라는 것입니다. 결과는 돌려주지 않습니다. `bh_model`이 있는 문서는 배열 셋을 더합니다(선형 문서의 배열과 요약은 그대로).

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `magnetic_coenergy` | (K + 1,) | J | 공에너지 ∫∫B dH |
| `iteration_count` | (K + 1,) | 1 | 걸음마다의 Newton 반복 수, 정지 상태에서 0 |
| `maximum_magnetic_flux_density` | (K + 1,) | T | `bh_model` 재료의 사면체에 걸친 가장 큰 \|B\|(메시 전체가 아님) |

요약에 `saturable_iron`이 더해집니다: 영역, 끝의 공에너지, 가장 큰 철심 \|B\|, 가장 큰 Newton 횟수. 엔진의
[걸음 안내](../galerkin/transient_eddy_current_3d.md#포화-철심)가 적용됩니다. 포화 무릎 근처에서 전류를 따르려면
dt ≲ L_inc/(10 R)이 필요합니다.

**`W-CURRENT-STEP`.** 첫 연구 시각의 값이 0이 아닌 전류(상수, 또는 0에서 시작하지 않는 사인이나 표)로 구동하는 포트는
정지 상태의 전류 계단입니다. 후진 Euler 한 걸음 뒤에 BDF2를 시작하면(기본값) 계단 뒤 포트 전압이 아래로 넘치므로, 문서는
그 포트의 `current` 경로에 이 경고를 받고, 경고는 `physics.<n>.backward_euler_steps: 2`를 이름으로 알립니다. 전압 구동,
0에서 시작하는 전류, `backward_euler_steps` ≥ 2, `time_integration: "backward_euler"`에는 경고가 없습니다. **전도하는**
포화 철로 들어가는 전류 계단도 걸음 규칙과 상관없이 이 경고를 받습니다. 그런 계단은 dt가 포화한 표면 셀의 확산 시간
μ_d σ h²(μ_d는 그곳의 미분 투자율)보다 작지 않으면 시간에서 분해되지 않으므로, 경고는 대신 짧은 경사를 쓰거나 첫 걸음들의
손실과 에너지 수지를 실행의 정확도로 읽지 말라고 합니다.
[전류 계단](../galerkin/transient_eddy_current_3d.md#전류-계단)을 보세요.

[`transient_eddy3d_saturable_rod_inrush.json`](../../../../../../examples/simcase/transient_eddy3d_saturable_rod_inrush.json)은
`transient_eddy3d_rod_step.json`의 막대를 전도하지 않는 철(Frohlich, μ_i 1000, B_s 1.6 T)로 바꾸고 솔레노이드를 0.5 Ω을
거쳐 10 V로 구동한 문서입니다. 정상 20 A(H = 4e4 A/m, 막대에서 약 1.60 T), 5 µs까지 25 ns씩 200걸음입니다. 포화 전 인덕턴스 L0로는 τ0 = L0/R = 15.8 µs이지만, 철이 포화해 전류는 1 µs 안에 20 A에 이릅니다.
2026-12-24 전의 예제는 같은 걸음 수로 3 τ0까지 풀어 돌입 구간에 네 걸음뿐이었고, 있지도 않은 최대 전류 22.1 A를 냈습니다. 이 회로의
전류는 V/R을 넘지 않습니다. **포화하는 코일은 포화한 뒤의 인덕턴스로 시간 간격을 정하십시오.**

```python
inrush = run(Document.load("examples/simcase/transient_eddy3d_saturable_rod_inrush.json"))
inrush.current[:, 0]                   # 돌입 전류, A
inrush.maximum_magnetic_flux_density   # (K + 1,) T
inrush.iteration_count                 # (K + 1,) 걸음마다의 Newton 반복 수
```

### 포화 철심: 검증

`tests/simcase/test_em_transient_eddy3d_saturable.py`에 구현보다 먼저 등록한 확인이 있습니다(2026-12-22, 코드 전 개정 넷).
S2와 S3의 기준은 돌입 문서에서 방법을 탐침한 뒤 정했고, 나머지는 정확하거나 눈가림입니다. 기준값은 무한 솔레노이드의 닫힌 식
λ(i) = πa² B(i/h) + μ0 (i/h) [π(b² − a²) + ∫_b^c τ² 2πr dr](막대는 σ = 0이라 걸음마다 정자기이고 막대 안에서 균일)과 회로식
dλ/dt = V − R i(λ)를 SciPy(LSODA, rtol 1e-11)로 푼 값이며, B(H)는 시험에 적은 Frohlich 법칙입니다. Linux에서 Haswell과
SkylakeX OpenBLAS 커널(스레드 하나)로 쟀고, 보인 자릿수까지 같습니다.

| 확인 | 사례 | 기준 | 측정 |
|---|---|---|---|
| S1 | 시험이 만든 galerkin 호출(자체 권선·곡선·구동)과 예제, 그리고 다시 읽은 메시 | SHA-256 같음 | 같음 |
| S2 | L0에서 2026-12-24 전의 예제(3 τ0까지): 100, 200, 400걸음의 시간에 걸친 최대 \|λ − λ_ODE\| / 최대 λ_ODE | 200에서 ≤ 6e-2; 줄어듦 | 7.7e-2, 2.87e-2, 1.69e-2 |
| S3 | S2의 문서: 200걸음 끝의 λ를 닫힌 λ(i)와, L0, L1, L2(메시 오차) | L0에서 ≤ 2e-2; 줄어듦 | −7.5e-3, −4.1e-3, −2.2e-3 |
| S3, 보고 | 시간에 걸친 최대 전류 오차(포화 무릎; 엔진의 N3r) | — | 200걸음에서 0.104 |
| S4 | 선형 예제 둘의 전후 | 배열 SHA-256 같음; 요약은 옛 키에 둘을 더하고 옛 값 그대로 | 배열 같음; 요약은 **등록 미달(registered, not met)**: `defaults_applied`에 `backward_euler_steps: 1`이 들어가고, 스스로 정지 상태의 10 A 전류 계단인 막대 계단 예제가 이제 `W-CURRENT-STEP`을 받습니다. 다른 값은 모두 그대로 |
| S5 | 전도하는 막대(σ = 2e6 S/m), 30 τ_rod 동안 일정한 20 A, 시작 두 걸음, 같은 곡선의 `em.magnetostatics3d`와 | B ≤ 1e-8 | 2.9e-12 (Haswell), 2.7e-12 (SkylakeX) |
| S6 | `maximum_magnetic_flux_density`를 시험이 다시 계산한 막대의 \|B\|와; `iteration_count`는 정지 상태 0, 뒤에 ≥ 1; 끝에서 공에너지 + 에너지 = λ i | 같음; 적은 대로; ≤ 1e-8 | 같음; 충족; 2.3e-9(최대 1.63 T, Newton 많아야 5번). 2026-12-24 전의 예제: 6.1e-9(1.64 T, 6번) |
| S6b, 사후 | 가장 큰 \|B\|가 철 밖에 있는 사례(외곽 껍질에 약한 곡선, 막대는 공기): 철의 최대와 메시의 최대 | 철 최대 < 메시의 0.1배; `maximum_magnetic_flux_density`가 철의 값과 같음 | 2.7e-3 T 대 5.2e-2 T; 같음 |
| S7 | 거부(`relative_permeability`와 함께인 곡선, 모르는 곡선 종류, 빠진 키, 엔진이 거부하는 표, 자석) | 하나씩, 코드와 경로 | 충족 |
| S8 | 일정 전류 계단에 `W-CURRENT-STEP`, 전압 구동·0에서 시작하는 전류(사인, 경사)·시작 두 걸음·후진 Euler에는 없음 | 적은 대로 | 충족 |
| S8b | 전도하는 철로 들어가는 전류 계단은 시작 두 걸음에서도 경사 안내로 경고; 전도하지 않는 철이나 경사는 없음 | 적은 대로 | 충족 |
| S9 | 곡선 값의 `explain`과 `fix`; 고친 문서가 비트 단위로 같게 실행 | 충족 | 충족 |
| S10 | simcase의 등록부·슬롯·제공자·결과 형식·Studio 단위·예제 표·기하·단위·거부 시험과 `tools/capability_table.py --check` | 통과 | 2328 통과, 3 건너뜀(두 커널); 확인 통과 |
| S11 | 주입 결함(J1 곡선을 엔진에 넘기지 않음; J2 최대를 모든 사면체에서) | 모두 잡힘 | J1 잡힘(λ 오차 0.92); J2는 S6에서 **등록 미달(registered, not met)**: 예제에서는 막대가 가장 큰 \|B\|를 가져 두 최대가 같음; S6b(사후)에서 잡힘 |
| S12 | `backward_euler_steps: 2`가 2를 준 galerkin 호출과 같음; 0과 201(`E-DOMAIN`), 1.5(`E-DOMAIN`), `true`(`E-VALUE-FORM`) 거부 | 적은 대로 | 충족; 분수는 다른 개수처럼 문서 층이 `E-DOMAIN`으로 거부하며, 개정은 `E-CONTRACT`라 적었음 |
| S13 | `relative_energy_balance`를 시험이 다시 계산한 잔차와; 예제에서 | 1e-12; ≤ 1e-2 | 충족; −1.4e-4. 2026-12-24 전의 예제: −7.6e-4 |

새 시험은 기본으로 42초 걸립니다(스레드 하나). S2·S3의 계열과 S5는 느린 시험입니다.

## 검증

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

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

**회로가 있을 때**(`tests/simcase/test_em_transient_eddy3d_circuit.py`). 구현 전에 등록하고(2026-12-23) OpenBLAS Haswell과 SkylakeX로
측정했습니다.

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| D5 | 문서와, 시험이 직접 만든 소자·벽·단자·권선으로 부른 엔진: 코일에 방전, 도선과 코일의 직렬, 환류 다이오드가 있는 차단 | 모든 배열의 SHA-256 같음 | 셋 모두 같음 |
| D7 | 이 종류와 `em.rotating_machine2d`의 예제, RL 계단을 회로 없이 고치기 전과 후에; 한 번 측정 | 바이트까지 같음 | 같음 |
| P1 | 공기 중 코일의 RL 계단, L은 `em.magnetostatics3d`에서, τ/200 걸음으로 1, 2, 5 τ | V/R의 1e-4 이하 | 3.8e-6, 2.8e-7, 1.6e-7 |
| P2 | 구리 막대가 든 코일에서 전원과 저항을 코일 자신의 `voltage`, `resistance`와 | ≤ 1e-10 | 6.8e-15 |
| P5 | 흡수 전력의 합 | 최댓값의 1e-10 이하 | 5.2e-15 |
| X3 | 길 없는 차단; 걸음마다 바뀌는 다이오드 | 코드와 경로 | 충족 |
| R3 | 메싱 전의 거부 여덟 가지 | 코드와 경로 | 모두 |

## 한계

- 선형 재료, 또는 단일값 등방 B-H 곡선의 포화 철심(히스테리시스·적층 없음). 자석은 없습니다. 최저차 Nédélec 사면체,
  정지 상태에서 시작, 균일한 시간 걸음.
- z에 평행한 축의 다발 솔레노이드와 자속벽 단자 사이의 고체 도체만. 인가 벽 장과 운동은 없습니다. 회로는
  선형 재료에서만 됩니다.
- 구멍 있는 도체(고리, 구멍 난 판)는 풀 수 없습니다. 엔진의 게이지가 다중 연결 공기 영역을 거부합니다
  ([엔진 한계](../galerkin/transient_eddy_current_3d.md#한계)).
- 시각마다의 배열은 모든 사면체를 모든 시각에 담습니다. 그 크기가 2 GiB를 넘는 실행은 거부합니다.
- Studio는 이 종류를 돌리지 않습니다.
