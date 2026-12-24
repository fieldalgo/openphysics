# 2D 과도 와전류(`em.transient_eddy2d`)

[English](../../../../../packages/simcase/em_transient_eddy2d.md) | **한국어**

[문서 홈](../../index.md)

`em.transient_eddy2d`는 버전 1 구성 요소 하나의 재료 영역에서 선형 와전류를 정지 상태부터 시간 영역으로 풉니다:
`2d`(깊이 1 m당 평면 퍼텐셜 A_z) 또는 `axisymmetric`((r, z)의 원주 퍼텐셜 A_phi, 한 바퀴 전체). 연구의 균일한
시각에서 P1 삼각형으로 [`galerkin.transient_eddy_current`](../galerkin/transient_eddy_current.md)
(`solve_transient_eddy_current`, `solve_transient_axisymmetric_eddy_current`)를 BDF2(기본)나 후진 Euler로
부릅니다. 메시는 열 문서의 영역 메시입니다. Studio의
[2D 자기](workspace.md#2d-자기) 페이지가 이 종류를 열고 값을 고쳐 실행합니다.

```python
from simcase import Document, run

bars = run(Document.load("examples/simcase/transient_eddy_busbar_pair.json"))
bars.time                         # (K + 1,) s; 0번은 정지 상태
bars.current                      # (K + 1, 도체) A
bars.joule_power                  # (K + 1,) W/m, 평면 구성 요소
coil = run(Document.load("examples/simcase/transient_eddy_coil_over_plate.json"))
coil.drive                        # (K + 1, 코일) V, 코일마다 단자 전압
```

[`transient_eddy_busbar_pair.json`](../../../../../../examples/simcase/transient_eddy_busbar_pair.json)은 40 mm 자속 벽
상자 속 4 × 4 mm 구리 막대 둘에 2 kHz ±1 A(위상 ±90°의 사인)를 흘리며, 두 주기를 100단계로 풉니다.
[`transient_eddy_coil_over_plate.json`](../../../../../../examples/simcase/transient_eddy_coil_over_plate.json)은 구리판
위의 20턴 코일(축대칭)에 1 kHz 1 A를 흘립니다.
[`transient_eddy_capacitor_discharge.json`](../../../../../../examples/simcase/transient_eddy_capacitor_discharge.json)은
100 V로 충전한 10 µF 콘덴서를 0.1 Ω을 거쳐 그 코일에 방전합니다([회로](#회로)).

3D는 [3D 과도 와전류(`em.transient_eddy3d`)](em_transient_eddy3d.md).

## 키

| 키 | 뜻 |
|---|---|
| `physics.<n>.conductors` | 평면만: `{이름: {"region": r, "current": I}}` 또는 `"electric_field": E`(V/m), 알짜 전류나 길이 방향 전기장으로 구동하는 고체 도체 |
| `physics.<n>.coils` | 축대칭만: `{이름: {"region": r, "turn_count": N, "current": I}}` 또는 `"electric_potential": V`와 `"resistance": R`(그때 필수), 권선 코일 |
| `physics.<n>.prescribed_magnetic_vector_potential` | `{경계: Wb/m}`, 자속 벽; 평면 구성 요소에서 필수(귀환 경로), 축대칭에서는 선택(축에서 A_phi = 0) |
| `physics.<n>.time_integration` | `"bdf2"`(기본) 또는 `"backward_euler"` |
| `physics.<n>.core_loss` | 선택: 철심 영역마다의 손실 법칙과 `period`. [철손](#철손)을 보십시오 |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, 균일 간격, 최대 20,001개 시각 |

구동은 상수(첫 단계부터 작용), `{"waveform": "sine", "amplitude", "frequency", "phase"}`(진폭 · sin(2πft + 위상),
위상은 deg나 rad), `{"waveform": "table", "time": [...], "values": [...]}`(구간 선형, 첫 시각 전에는 첫 값, 마지막
시각 뒤에는 마지막 값을 유지)입니다. 구동이 없는 도체나 코일은 0 A를 흘립니다. 재료는 `electrical_conductivity`(기본
0 S/m)와 실수 `relative_permeability`(기본 1)를 주고, 코일의 재료는 전도도가 없습니다. `frequency`,
`magnetic_material`, `element_order`, `initial_magnetic_vector_potential`은 이름으로 거부합니다. 엔진 자신의
거부(균일하지 않은 시간 격자)는 메싱 뒤에 물리 항목에서 `E-CONTRACT`로, 엔진의 말로 나옵니다.

**시간 단계와 메시의 경고.** `circuit`이 없을 때:

- `W-WAVEFORM-SAMPLING`(`study.time`), 풀기 전: 사인의 한 주기에 걸음이 `bdf2`에서 25개, `backward_euler`에서 40개보다 적습니다. t = 2π/걸음 수일 때 `bdf2`는
  유도 전기장을 t²/3, 그 손실을 2t²/3만큼 크게 내고(25걸음에 4 %), 후진 오일러는 표피 효과 아래의 손실을 약 t/4만큼 바꿉니다.
- `W-WAVEFORM-SAMPLING`, 푼 뒤: 저항을 거쳐 상수 전압에 이은 코일의 전류가 첫 걸음 뒤에 마지막 값의 25–95 %입니다. 시상수 L/R마다 n걸음이면 이 몫은
  1/(1 + n)입니다. 3걸음보다 적으면 전류가 오르는 모양을 따라가지 못합니다. 한 걸음보다 훨씬 적으면 전류는 실제로도 이미 자리를 잡았습니다.
- `W-SKIN-DEPTH`(`mesh.element_size`): 가장 높은 사인 주파수에서 전도 영역의 표면에 표피 깊이마다 요소가 하나보다 적습니다
  ([규칙](em_eddy_current2d.md)).

각각 제 경로에서 `accept`하며, `--strict`는 3으로 끝납니다. 표 구동, 상수 전기장으로 구동하는 고체 도체, 회로는 이렇게 판정하지 않습니다.

## 회로

`physics.<n>.circuit`을 주면 코일이나, 평면 구성 요소의 도체와 권선을 집중 소자 회로에 잇고,
[`galerkin.circuit_eddy_current`](../galerkin/circuit_eddy_current.md)가 자기장과 회로를 함께 풉니다.

```json
"coils": {"coil": {"region": "winding", "turn_count": 20, "nodes": ["b", "0"]}},
"circuit": {"ground": "0", "elements": {
  "bank": {"element": "capacitor", "nodes": ["a", "0"], "capacitance": "10 uF", "electric_potential": "100 V"},
  "wire": {"element": "resistor", "nodes": ["a", "b"], "resistance": "0.1 Ohm"}}}
```

| `element` | 값 |
|---|---|
| `resistor` | `resistance`, 0보다 큼 |
| `inductor` | `inductance`, 0보다 큼; 전류는 0에서 시작 |
| `capacitor` | `capacitance`, 0보다 큼; 선택 `electric_potential`은 첫 시각의 전압(없으면 0 V) |
| `voltage_source` | `electric_potential`, 위와 같은 구동 |
| `current_source` | `current`, 위와 같은 구동 |
| `diode` | `resistance`(도통)는 `blocking_resistance`보다 작음; 선택 `electric_potential`은 문턱 전압으로 수 하나(없으면 0 V) |
| `switch` | `resistance`(닫힘)는 `blocking_resistance`(열림)보다 작음; `time`은 상태가 뒤집히는 시각; 선택 `closed`는 첫 시각 전의 상태(없으면 `false`) |

- `nodes`는 [양, 음]입니다. 전압은 v(양) − v(음)이고, 전류는 소자를 양의 절점에서 음의 절점으로 지날 때 양수입니다. 그래서
  전력을 공급하는 전원은 흡수 전력이 음수입니다.
- 도체의 양의 전류는 +z, 곧 그림에서 나오는 쪽으로 흐르고, 권선에서는 각 변의 `direction`으로 흐릅니다. 코일에서는 +φ로 흐릅니다. r이 오른쪽, z가 위일 때
  그림 속으로 들어가는 쪽이며 `current_density`와 같습니다.
- 코일, 도체, 권선은 저마다 `nodes`를 적고 `current`, `electric_potential`, `electric_field`, `resistance`는 적지 않습니다. 권선의
  저항은 회로에 둡니다. 다른 곳에 쓰지 않은 절점을 적으면 열린 상태이고, 같은 절점을 두 번 적으면 단락입니다.
- `ground`는 0 V인 절점입니다(없으면 `"0"`). 모든 절점에서 접지로 가는 길이 있어야 합니다.
- 평면 구성 요소는 `depth`를 줍니다. 회로의 전류와 전압은 z 방향으로 이 길이에 대한 값입니다.
- `windings`는 평면 구성 요소의 연선 권선이며 회로가 있어야 합니다:
  `{이름: {"sides": {영역: {"turn_count": N, "direction": "+z" | "-z"}}, "nodes": [양, 음]}}`. 권선끼리는 영역을 함께 쓸 수 있습니다.
- 소자, 코일, 도체, 권선의 이름은 모두 달라야 합니다.

**단계가 따라가지 못하는 뜀.** 콘덴서의 전압, 또는 인덕터의 전류나 권선의 쇄교 자속이 한 단계에 그 실행 전체 범위의 절반 넘게 바뀌면
`W-CIRCUIT-IMPULSE`가 그 소자를 알립니다. 이상 전압원을 콘덴서에 바로 걸거나, 저항이 아주 작아 RC가 단계보다 짧으면 전류가 약 C ΔV/dt가
됩니다. 단계를 1/10로 줄이면 전류가 10배가 됩니다. 0이 아닌 값에서 시작하는 전류원을 코일이나 인덕터와 직렬로 두면 첫 전압이 그렇습니다. BDF2에서는 다음 단계에 크기가 절반이고
부호가 반대인 거짓 값이 나옵니다. 요약의 `largest_*`도 이 값이고, 두 단계의 에너지도 틀립니다. 전원을 천천히 올리거나, 실제 회로의 저항을
넣거나, 단계를 시간 상수보다 짧게 하세요.

**경고가 없어도 값이 단계에 달릴 수 있습니다.** 범위의 절반보다 작은 뜀은 알리지 않습니다. 3 V로 충전한 1 µF를 ±10 V, 1 kHz 사인 전원에 바로 걸면 최대
전류가 2 ms를 200단계로 풀 때 0.237 A, 2,000단계로 풀 때 2.94 A입니다. 100단계로 푼 무작위 회로 240개 가운데 96개는 단계를 1/10로 줄이자 최대 전류나 전압이 5배 이상
커졌고, 그중 62개에는 경고가 없었습니다. 단계가 따라간 94개에는 경고가 하나도 없었습니다. 최댓값이 중요하면 더 짧은 단계로 다시 풀어 비교하세요.

**대칭 장치의 일부.** 실행은 모델에 있는 것만 압니다. 평면 구성 요소가 장치의 1/m이고 나뉜 부분이 직렬로 이어지면, `depth`에 실제 길이의
m배를 주고 감은 수, 저항, 전원은 실제 장치의 값 그대로 두세요. 그러면 전압, 전력, 에너지가 장치 전체의 값입니다. 대칭면이 자른 고체 도체에는
맞지 않습니다. 두 반쪽이 병렬이기 때문입니다. z가 일정한 면으로 자른 축대칭 코일에는 바꿀 깊이가 없습니다. 회로의 전압, 저항, 인덕턴스를 1/m로,
정전용량을 m배로 주세요. 전류는 실제 값이고 전압, 전력, 에너지는 1/m입니다.

**다이오드와 스위치.** 스위치와 환류 다이오드:

```json
"q": {"element": "switch", "nodes": ["a", "b"], "resistance": "10 mOhm", "blocking_resistance": "1e4 kOhm",
      "closed": true, "time": {"unit": "ms", "values": [4]}},
"d": {"element": "diode", "nodes": ["0", "b"], "resistance": "10 mOhm", "blocking_resistance": "1e4 kOhm",
      "electric_potential": "0.7 V"}
```

- 다이오드는 첫째 절점에서 둘째 절점으로 도통합니다. `blocking_resistance`는 1e8 Ω(1e5 kOhm) 이하로 두세요. 더 크면 전압의 자릿수를 잃습니다.
- 스위치의 시각은 모두 `study.time`의 시각이어야 하고, 새 상태는 다음 단계부터 작용합니다.
- 권선이나 인덕터의 전류에 다른 길이 없는데 스위치가 열리면 풀이 중에 그 스위치의 경로에서 `E-INTERRUPTED-CURRENT`로 거부합니다.
  환류 다이오드, 권선에 나란한 저항, 스너버로 전류의 길을 만들어 주세요.
- `W-DIODE-CHATTER`는 네 단계 내리 상태가 바뀌는 다이오드를 알립니다. 그 상태는 회로가 아니라 시간 단계를 따릅니다.
- 모델과 끊긴 전류의 판정은 [엔진 문서](../galerkin/circuit_eddy_current.md#diodes-and-switches)에 있습니다.

접지로 가는 길이 없는 절점, 전압원만의 고리, 전류원만의 절단, 잘못된 키는 모두 메싱 전에 거부합니다.

## 결과

`fields.npz`에는 메시, `time`, `magnetic_vector_potential` (K + 1, N), 삼각형과 시각마다 `magnetic_flux_density`와
`current_density`, 도체나 코일과 시각마다 `current`와 `electric_field`(평면) 또는 `electric_potential`(축대칭),
시각마다 줄 손실과 자기 에너지(평면에서는 깊이 1 m당)가 있습니다. `summary.json`은 도체나 코일마다 마지막 시각의
전류와 구동 값, 그 최대 크기, 마지막 시각의 손실과 에너지, 최대 손실을 줍니다.

회로가 있으면 배치는 `em-transient-eddy2d-circuit-p1-v1`과 `em-transient-eddy-axisymmetric-circuit-p1-v1`입니다. 이때 전력과
에너지는 구성 요소의 깊이 전체의 값이고(`joule_power`는 W, `magnetic_energy`는 J), 모든 소스의 구동은 전압
`electric_potential`입니다. 이름마다 열 하나인 배열이 더 있습니다.

| 배열 | 열 |
|---|---|
| `element_current`, `element_electric_potential`, `element_electric_power`(흡수) | 모든 소자, 그다음 모든 코일, 도체, 권선 |
| `node_electric_potential` | 모든 절점 |
| `flux_linkage` | 모든 코일과 권선 |
| `stored_energy` | 모든 인덕터와 콘덴서 |

`numerical_dissipation`은 단계마다 전원이 공급했으나 손실에도 저장 에너지에도 잡히지 않은 에너지(J), 곧 시간 단계가 잃은 몫입니다. 요약은 그 최댓값과
시각, 합, 그리고 견줄 값인 `largest_total_stored_energy`를 줍니다. BDF2의 다음 단계가 에너지를 되돌려 합에서는 뜀이 가려질 수 있으니 최댓값도 보고,
스위치가 열리는 곳에서도 확인하세요. 한 주기를 20단계로 푼 LC 회로는 열 주기에 에너지의 절반쯤을 잃습니다.

다이오드나 스위치가 있으면 `element_conducting`(0 또는 1, 다이오드와 스위치마다 열 하나)이 더 있고, 요약에 소자마다의
`state_change_count`가 있습니다.

`summary.json`의 `field_components`가 열의 이름을 적습니다. `circuit` 블록은 소자마다 마지막 시각의 값과 최대 크기를 줍니다. 0번은
전원이 작용하기 전의 상태로, 콘덴서에만 전압이 있습니다.

## 철손

선택 블록 `core_loss`는 실행의 **마지막** `period` 동안 철심 영역의 자기 손실을 냅니다. 주기 파형이면 모두 됩니다(iGSE). 법칙과 계수는
[`em.eddy_current2d`](em_eddy_current2d.md#철손)와 같고, 이 종류에서는 주기도 적습니다:

```json
"core_loss": {"regions": {"core": {"law": "steinmetz", ...}}, "period": "20 ms"}
```

- 주기는 시간 간격의 정수배(2 이상)이고, 모든 사인 구동의 주기가 그 안에 정수 번 들어가야 합니다. 아니면 거부합니다.
- 표 구동은 모두 이 주기로 되풀이되어야 합니다. 한 주기 앞의 자신과 범위의 1e-3보다 많이 다르면 거부합니다. 주기가 틀렸거나 구동이 아직
  변하고 있는 것입니다. 실행이 한 주기뿐이면 확인할 수 없고, 경고가 그렇게 알립니다.
- 사인 구동마다 한 주기에 적어도 20걸음이 필요하고, 적으면 거부합니다. 정착한 사인의 손실은 20걸음에서 `em.eddy_current2d`와 0.6 %,
  100걸음에서 0.03 % 안으로 맞았습니다.
- 표 구동의 꺾임점은 시간 걸음 위에 두십시오. 걸음에서만 읽은 구동 자체의 손실이 표의 손실과 1e-2 넘게 다르면 풀기 전에 `W-WAVEFORM-SAMPLING`으로 경고하고
  그 비를 적습니다. 시험의 Steinmetz 법칙(지수 1.4와 2)에서:

  | 구동 | 주기당 걸음 수: 비 |
  |---|---|
  | 삼각파, 꺾임점이 1/4과 3/4 | 6: 0.52, 20: 1.00, 22: 0.86, 30: 0.90 |
  | 사각파, 모서리가 주기의 2 % | 20: 0.53, 40: 0.69, 100: 1.00 |
  | 10 %의 50차 고조파가 있는 사인 | 25~100: 0.25, 400: 0.98 |

  모두 손실이 작게 나오는 쪽입니다. 이 비는 B가 전류를 따라가는 철심의 값입니다.
- 이 손실은 정착한 주기 장의 값입니다. `summary.json`은 쓴 구간(`start`, `end`, `steps`), 구간 양 끝의 자속 밀도 차이와 앞 주기와의
  차이(둘 다 범위로 나눈 최댓값), 앞 주기에서 손실이 바뀐 정도를 적습니다.
- 양 끝이 1e-2보다 많이 다르면 거부합니다. 일정한 자속 밀도도 철손이 없으므로 거부합니다. 양 끝의 차이가 1e-3을 넘거나, 자속 밀도가 앞 주기와
  5e-3 넘게 다르거나(구동은 되풀이되지만 장이 정착하지 않음), 손실이 1e-2 넘게 바뀌었거나, 구간 앞에 온전한 주기가 없으면
  `W-PERIODIC-STATE`로 경고합니다. 켤 때의 전류는 천천히 줄 수 있으니 주기를 늘려 비교하십시오.
- 이 종류에서 `W-LAMINATION-THICK`([강판과 표피 깊이](em_eddy_current2d.md#철손))은 풀이 뒤에 나옵니다. 마지막 주기의 자속 밀도를 고조파로 나누고
  고조파마다 제 표피 깊이로 셈합니다. 고전 성분이 표피 깊이 1배의 사인보다 더, 곧 0.16 % 넘게 크면 냅니다.
- 합계는 평면 구성 요소에서 `core_loss_per_depth`(W/m)이고 깊이가 있으면 `core_loss`(W)도 냅니다. 축대칭에서는 `core_loss`(W, 한 바퀴
  전체)입니다.

E4, `W-WAVEFORM-SAMPLING`이 적는 비와 실제로 푼 손실의 비(기준은 주기당 200걸음)를 2e-2까지 비교: 등록, 미충족. 구리 막대에서 사각파는 20걸음에 0.525 대 0.556,
40걸음에 0.693 대 0.720이었고, 삼각파는 9e-3 안이었습니다. 막대의 와전류가 B의 모서리를 무디게 합니다. 막대가 1e5 S/m이면 넷 모두 1e-3 안에서 맞습니다.

블록이 없는 문서의 결과는 전과 바이트까지 같습니다.

## 검증

`tests/simcase/test_em_transient_eddy2d.py`에 구현 전에 등록한 검사(2026-12-21)가 있습니다. (e1)은 막대 예제를 열
주기, 주기당 200단계로; (e2)는 코일 예제를 같게; (e3)은 공기 중 (e2)의 코일에 0.1 Ω을 거친 1 V 계단; (e4)는 (e1)에
상수 ±1 A를 20 ms까지 유지한 것입니다. Linux에서 2026-12-21에 측정:

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| E1 | `simcase.run`과 같은 메시에서 시험의 호출 가능 구동으로 부른 galerkin 풀이, (e1)–(e4) | 모든 배열의 SHA-256 같음 | 넷 모두 같음 |
| E2 | (e2) 마지막 주기의 첫 푸리에 계수를 1 kHz `em.eddy_current_axisymmetric`과 | 코일 전압 진폭을 \|Z\| · 1 A와, 평균 손실을 ½ Re Z · (1 A)²와, 각각 ≤ 2e-3 | 3.14e-4; 1.70e-4(\|Z\| 0.0566368 Ω, Re Z 0.0049933 Ω) |
| E3 | (e4)의 20 ms를 같은 메시, 같은 전류의 `em.magnetostatics2d`와 | A에서 rel ≤ 1e-6 | 6.27e-15 |
| E4 | (e3)을 (V/R)(1 − e^(−Rt/L))과, L = 2W/I²는 `em.magnetostatics2d`에서, τ_L/200 단계로 1, 2, 5 τ_L | V/R의 1e-4 이하 | 3.84e-6, 2.82e-7, 1.55e-7(L = 1.18397e-5 H) |
| E5 | 사인과 표 구동을 모든 시각에서 시험 자신의 식과; 표는 마지막 값을 유지 | 비트까지 같음 | 같음 |
| E6 | 거부: 균일하지 않은 시각, 자속 벽 없음(평면), 구동 둘, 저항 없는 전압 코일, 전도성 코일 재료, 모르는 파형, 단일 연구, 평면 구성 요소의 코일 | 코드와 경로 | 여덟 모두 |

**회로가 있을 때**(`tests/simcase/test_em_transient_eddy2d_circuit.py`). 구현 전에 등록하고(2026-12-23) Linux에서 OpenBLAS
Haswell과 SkylakeX로 측정했습니다. C2와 C3은 이미 결과를 아는 엔진 시험의 메시, 단계, 기준을 씁니다.

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| D1 | 문서와, 시험이 직접 만든 소자로 부른 엔진: 코일, 막대 둘, 평면 권선 | 모든 배열의 SHA-256 같음 | 셋 모두 같음 |
| D2 | 회로가 없는 문서 여섯을 고치기 전과 후에: 배열, 요약(시간 측정 제외), 로그; 한 번 측정 | 바이트까지 같음 | 같음 |
| C1 | E4의 RL 계단을 전원과 저항으로 | V/R의 1e-4 이하 | 3.84e-6, 2.82e-7, 1.55e-7 |
| C2 | 직렬 RLC, 감쇠비 0.1, 1, 3: 전류; 1 V 계단의 콘덴서 전압 | 최댓값의 2e-4, 5e-4, 3e-3; 2e-4 V | 8.8e-5, 2.3e-4, 1.45e-3; ≤ 7.6e-5 V |
| C3 | 콘덴서의 방전, 감쇠비 0.1 | 2e-4 | 8.8e-5; 7.6e-5 V |
| C4 | 전원과 저항을 코일 자신의 `electric_potential`, `resistance`와 | ≤ 1e-10 | 7.7e-15 |
| C5 | 같은 문서를 F, kV, kOhm, nH, ms로 | ≤ 1e-12 | 0 |
| C6 | 흡수 전력의 합 | 최댓값의 1e-10 이하 | 2.2e-14 |
| R1 | 메싱 전의 거부 25가지 | 코드와 경로 | 모두 |

**다이오드와 스위치가 있을 때**(`tests/simcase/test_em_transient_eddy2d_switching.py`). 구현 전에 등록하고(2026-12-23) 같은 두 커널에서
측정했습니다. K1–K3은 이미 결과를 아는 엔진 시험의 메시, 단계, 기준을 씁니다.

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| D3 | 문서와, 시험이 직접 만든 소자로 부른 엔진: 정류기, 벅 변환기, 환류 다이오드가 있는 차단 | 모든 배열의 SHA-256 같음 | 셋 모두 같음 |
| D4 | D1의 회로 문서 셋을 다이오드와 스위치를 넣기 전과 후에; 한 번 측정 | 바이트까지 같음 | 같음 |
| K1 | 반파 정류기, 주기당 1,200단계, 문턱 0과 0.7 V, 닫힌 식과 | 최대 전류의 1e-4 이하 | 3.7e-5, 3.8e-5 |
| K2 | 전파 브리지의 출력 전압 | 10 V의 1e-6 이하 | 1.9e-9 |
| K3 | 벅 변환기의 처음 열 주기, 주기당 40단계, 정확한 사상과: 전류; 출력 전압 | 최댓값의 1e-3 이하 | 4.5e-4; 3.2e-4 |
| X1 | 길 없는 차단; 환류 다이오드가 있는 같은 차단 | 스위치에서 `E-INTERRUPTED-CURRENT`; 풀림 | 충족 |
| X2 | 단계마다 바뀌는 다이오드 | 다이오드에서 `W-DIODE-CHATTER` 하나, K1–K3에는 없음 | 충족 |
| R2 | 메싱 전의 거부 13가지 | 코드와 경로 | 모두 |

독립 검토 둘 뒤(2026-12-23), 고치기 전에 정한 기준으로: 1 µF에 계단 전원을 바로 걸 때와 1 mΩ을 거칠 때, 코일과 인덕터에 전류 계단을 줄 때, 두 콘덴서를 스위치로 이을 때
`W-CIRCUIT-IMPULSE`가 나고 위의 모든 문서에서는 나지 않습니다. 단계를 1/10로 줄이면 최대 전류가 10.0배입니다(기준 1 %). 막대 쌍의 반쪽을 두 배 깊이로 푼 값은
전체와 전류 1.5e-5, 손실 4.9e-5 차이입니다(최댓값 대비, 기준 1e-2).

등록은 연구 시각의 둘째 형식 `{"start", "stop", "steps"}`도 적었습니다: 등록, 미충족. 모든 과도 종류가 같이 쓰는
연구 스키마가 태그 붙은 시각 배열만 받으므로 구현하지 않았고, 문서는 시각을 나열합니다(예제는 모두 적어 둡니다).

**시간 단계와 메시의 경고**(2026-12-24). 문턱은 앞서 푼 무작위 문서에서 골라 코드보다 먼저 등록했고, 아래는 새 무작위 문서입니다. 투자율 1인 막대에 감은 코일과 공기 중 코일을
베셀 함수와 지수 함수에 견줬습니다. 틀림은 5 % 넘는 차이, 맞음은 2 % 이내입니다. 기준은 경고 없이 틀린 문서가 없고, 경고한 문서 가운데 맞은 것이 10 % 이하인
것입니다.

| 문서 | 푼 것 | 틀림 | 경고 없이 틀림 | 경고 | 경고했으나 맞음 |
|---|---|---|---|---|---|
| `em.eddy_current_axisymmetric` | 186 | 42 | 0 | 50 | 1 |
| 사인, `bdf2` | 133 | 80 | 0 | 84 | 0 |
| 사인, `backward_euler` | 115 | 61 | 2 | 86 | 14 |
| 전압을 켠 코일 | 180 | 92 | 0 | 98 | 0 |

- `backward_euler`의 사인에서 경고 없이 틀린 문서가 없고 경고한 문서의 10 % 이하만 맞음: 등록, 미충족. 61개 중 2개가 조용했고(48걸음에 5.0 %, 40걸음에 5.5 %), 86개 중 14개(16 %)가 맞았습니다.
  그 14개는 모두 표피 깊이가 막대 반지름의 1.9배 이상이라 위상 오차가 손실을 거의 바꾸지 않습니다. 40걸음의 문턱은 옮기지 않았습니다.
- 막대가 철이면 틀린 문서 118개 중 18개에 경고가 없었습니다. 선형 요소는 축대칭 철심의 자속을 잃을 수 있고, 이 경고들은 그것을 보지 못합니다. 18개를 하나씩 살피지는 않았습니다.

## 한계

- 축대칭 구성 요소에서 `W-AXISYMMETRIC-FLUX`는 메시가 투자율이 큰 재료 옆에서 자속을 잃는다는 뜻입니다. 전압과 에너지가 대략 경고가 말하는 몫만큼
  작습니다([까닭과 크기](../galerkin/magnetostatics.md#투자율이-큰-재료-옆의-자속)).
- `core_loss`와 `circuit`은 아직 함께 쓸 수 없습니다. 철손은 소스 자신의 구동으로 주기를 확인하기 때문입니다.
- 스위치는 정해진 시각에만 뒤집히고 전압이나 전류에 따라 바뀌지 않습니다. 넷리스트는 읽지 않습니다. Studio는 회로가 있는 문서를
  실행하지 않습니다.
- 선형 재료만(B-H 곡선 없음), P1 삼각형, 정지 상태에서 시작, 균일한 시간 간격.
- Studio는 `core_loss` 블록과 그 결과를 보여 줍니다. 손실 법칙과 주기는 문서에서 고칩니다.
- Studio는 모양이 아니라 값을 고칩니다. 장은 보존 시각에서만 남깁니다(시계열은 모든 시각).
