# 압축성 유동 문서(`flow.compressible2d`)

[English](../../../../../packages/simcase/compressible_flow2d.md) | **한국어**

[문서 홈](../../index.md) · [simcase 개요](overview.md) · [문서 형식 0.3](document_format.md)

이 유형은 열량적으로 완전한 이상기체 하나의 2D Euler 방정식을
[`galerkin.compressible_flow`](../galerkin/compressible_flow.md)로 풉니다. 삼각형 위의 셀 중심 유한체적법으로
삼각형마다 값 하나를 두고, 명시적으로 시간 전진하며, SI 단위로 깊이 1 m당 계산합니다. 핵심 규칙은 둘입니다.
**모든 경계에는 조건이 정확히 하나 있어야 하고**(기본 벽은 없음), **유입·유출 조건의 오용은 이름으로 알립니다**.
문서만으로 증명되면 첫 걸음 전에 오류이고, 흐름에 따라 달라지면 엔진의 계수에서 나온 경고입니다.

```python
from simcase import Document, run, examples

wedge = run(Document.from_dict(examples.EXAMPLES["compressible_wedge_oblique_shock"]))
wedge.solved.pressure[-1]                 # (T,) 끝 시각의 삼각형별 압력, Pa
wedge.summary()["step_ratio"]             # 잰 걸음 수 / 예측 걸음 수
```

제공 예제: [`compressible_wedge_oblique_shock.json`](../../../../../../examples/simcase/compressible_wedge_oblique_shock.json).
마하 2 공기(100 kPa, 300 K)가 10° 쐐기로 들어오는 엔진 문서의 W1을 SI로 옮긴 것입니다. 영역은 0.8 m × 1 m,
쐐기는 x = 0.1 m에서 오른쪽 면까지의 빈 다각형, 요소 크기 25 mm, 3.456 ms까지 전진합니다. 정확한 경사
충격파는 β = 39.31°, p2/p1 = 1.7066입니다.

점성 형태(점착 벽, 상수 또는 Sutherland 수송)는 2단계이며 엔진의 점성 단계가 필요합니다. 그때까지 물리
항목의 `no_slip_wall`, `transport`, `transport_model`과 기체 기록의 `dynamic_viscosity`, `thermal_conductivity`는
이름으로 거부합니다(`E-CONTRACT`, "needs the engine's viscous stage").

## 형상, 격자, 기체

- 버전 1 블록에 `2d` 구성 요소 하나. [`flow.stokes2d`](flow2d.md)의 영역 경로에서 `mesh.element_size`로
  격자를 만듭니다. 축대칭 구성 요소는 거부합니다. 빈(void) 형상은 장애물이며 그 경계는 `outer`입니다.
- 기체 하나: 모든 영역의 재료가 같은 지역 기록이어야 하고, `heat_capacity_ratio`(맨 숫자, > 1)와
  `specific_gas_constant`(J/(kg K) 또는 kJ/(kg K))를 줍니다. `physmat:` 참조, 두 번째 재료, 빠진 물성은 거부합니다.
- 영역은 `initial_per_region`(충격파관의 두 반쪽)에만 쓰입니다.

## 물리 키

```json
"physics": {"gas": {
  "type": "flow.compressible2d",
  "initial": {"mass_density": "1.1614 kg/m^3", "velocity": ["694.4 m/s", "0 m/s"], "pressure": "100 kPa"},
  "supersonic_inflow": {"left": {"mass_density": "1.1614 kg/m^3", "prescribed_velocity": ["694.4 m/s", "0 m/s"],
                                 "pressure": "100 kPa"}},
  "supersonic_outflow": ["right"],
  "subsonic_inflow": {"<b>": {"total_pressure": "...", "total_temperature": "...", "flow_direction": [1, 0]}},
  "subsonic_outflow": {"<b>": {"pressure": "..."}},
  "slip_wall": ["bottom", "outer"],
  "periodic": [{"tags": ["bottom", "top"], "translation": ["0 m", "1 m"]}],
  "scheme": {"courant_number": 0.5, "riemann_solver": "hllc", "carbuncle_remedy": true,
             "reconstruction": "linear", "limiter": "venkatakrishnan"},
  "end_time": "3.456 ms"}}
```

- `initial`은 상태 하나(`mass_density`, `velocity`, `pressure`)이고, `initial_per_region: {영역: 상태}`는 재료
  영역마다 상태 하나를 줍니다(모든 영역, 한 번씩). 상수만 받습니다. 밀도와 압력은 > 0이어야 합니다(`E-DOMAIN`).
- **압력은 계기압이 아닌 절대압입니다.** 초기 압력, `supersonic_inflow` 압력, `subsonic_outflow` 배압,
  `total_pressure`가 0 Pa 이하이면 각자의 경로에서 `E-DOMAIN`입니다.
- **모든 경계**(영역의 면, 빈 형상이 있을 때 `outer`, `boundary_tags` 이름)는 맵 하나에만 들어갑니다. 빠진
  경계는 `physics.<이름>`에서 그 이름을 대며 `E-KEY-MISSING`, 두 맵에 든 경계는 두 번째에서 `E-CONTRACT`,
  모르는 이름은 `E-SELECTION-UNKNOWN`입니다. 경계 선택(selection)은 거부합니다. 조건은 면과 태그에 주세요.
  격자 모서리가 없는 영역 면(빈 형상에만 닿은 면)은 엔진 조건에서 뺍니다. 모든 모서리를 `boundary_tags` 항목이
  다른 태그로 바꾼 면은 따로 경계가 아닙니다. 조건은 그 태그에 주세요. 그 면에도 조건을 주면, 한 모서리에 두
  이름을 준 것처럼 그 경로에서 `E-CONTRACT`입니다(어느 모서리에도 닿지 않을 조건).

| 맵 | 엔진 조건 | 물리량 |
|---|---|---|
| `supersonic_inflow` | `SupersonicInflow(mass_density, prescribed_velocity, pressure)` | kg/m^3, m/s, Pa |
| `supersonic_outflow` | `SupersonicOutflow()` | — |
| `subsonic_inflow` | `SubsonicInflow(total_pressure, total_temperature, flow_direction)` | Pa, K, 방향(맨 숫자) |
| `subsonic_outflow` | `SubsonicOutflow(pressure)` | Pa |
| `slip_wall` | `SlipWall()` | — |
| `periodic` | 두 태그 모두에 `Periodic(tags=(a, b), translation)` | m |

- **단위.** 문서는 전부 SI이고, 다른 메뉴 단위는 엔진을 부르기 전에 SI로 읽습니다. 압력은 `total_pressure`를 포함해 Pa, kPa(MPa, bar,
  psi도), `total_temperature`는 K, mK, degC(절대), `translation`은 mm, m, `end_time`과 연구 시각은 us, ms, s,
  `specific_gas_constant`는 J/(kg K), kJ/(kg K)입니다. `density`는 `mass_density`의 별칭으로 거부합니다.
- `scheme`: 엔진의 키와 기본값이며 `defaults_applied`에 남습니다. `courant_number`는 (0, 1]입니다.
- **연구.** `{"type": "single"}`은 정상 용도입니다. 항목의 `end_time`까지 전진하고 마지막 상태를 남깁니다.
  `{"type": "transient", "time": ...}`는 연구 시각마다(최대 20,001개) 상태를 남기며 마지막 시각이 끝 시각입니다.
  이때 `end_time`은 거부합니다. 결과에는 t = 0도 들어갑니다.
- `max_steps`: 엔진의 걸음 한계. 기본은 예측 걸음의 3배이고, 정지한 영역에서 시작하면 6배입니다(정지 기체로의
  팽창에서는 |u| + c가 5 c0에 가까워질 수 있음). 한계에 이르면 `E-SOLVE-STOPPED`입니다.
- `maximum_cell_steps`(기본 2e9)와 `accept: {코드: 이유}`(경고를 이름으로 인정).

## 유입·유출 조건의 오용

문서만으로 증명되는 오용은 오류입니다. 곧은 영역 면에서는 격자 전에, 어떤 경계든 격자 뒤 첫 걸음 전에(각
모서리 옆 셀의 상태로) 거부합니다. 흐름에 따라 달라지는 오용은 경계 태그별 엔진 계수에서 나온 경고이며
`accept`로 인정할 수 있습니다. 마지막 출력 구간에서 늘어난 계수는 `summary.misuse_in_last_interval`에도 적습니다.

| 코드 | 언제 | 경로 |
|---|---|---|
| `E-INFLOW-DIRECTION` | `flow_direction`이 어떤 모서리에서 영역 안을 향하지 않음 | `physics.<n>.subsonic_inflow.<b>.flow_direction` |
| `E-INFLOW-DIRECTION` | `supersonic_inflow` 상태가 경계의 어느 모서리로도 들어오지 않고 어떤 모서리로 나감(1e-3 c 넘게; 속도 부호가 틀림). 검증은 영역 면에서, 실행은 첫 걸음 전에 모든 경계에서 | `physics.<n>.supersonic_inflow.<b>.prescribed_velocity` |
| `E-INFLOW-SUBSONIC` | \|u\| < c인 `supersonic_inflow` 상태. 메시지가 `subsonic_inflow`에 쓸 그 상태의 전압과 전온도를 알림 | `physics.<n>.supersonic_inflow.<b>` |
| `W-INFLOW-SUBSONIC-EDGES` | 상태가 일부 모서리로 1e-3 c와 c 사이의 수직 속도로 들어옴(검증: 영역 면, 실행: 모든 모서리). 경계를 따라 흐르는 상태(원방 면)나 나가는 상태는 경고하지 않음 | 같음 |
| `E-EXTRAPOLATED-INFLOW` | 초기 상태가 수직 마하수 1 이상으로 `supersonic_outflow`에 들어옴 | `physics.<n>.supersonic_outflow[i]` |
| `W-EXTRAPOLATED-INFLOW` | 검증: 초기 상태가 `supersonic_outflow` 면으로 1e-3 c에서 c 사이로 들어옴. 실행: `extrapolated_inflow_edge_stages` > 0 | 같음 |
| `W-OUTFLOW-PRESSURE-IGNORED` | 검증: 초기 상태가 `subsonic_outflow` 면을 초음속으로 떠나고 압력이 수직 충격파 압력보다 높지 않음, 또는 카벙클 처방을 켠 채 그 1.03배 안(아래의 붙잡히는 구간). 실행: `ignored_outflow_pressure_edge_stages` > 0 | `physics.<n>.subsonic_outflow.<b>.pressure` |
| `W-OUTFLOW-BACKFLOW` | 검증: 초기 상태가 `subsonic_outflow` 면으로 들어옴. 실행: `outflow_backflow_edge_stages` > 0 | `physics.<n>.subsonic_outflow.<b>` |
| `W-OUTFLOW-SHOCK-HELD` | 실행: 유출 압력이 미는 충격파가 메시에 붙잡혔을 수 있다고 엔진이 끝에 경고함(네 셀 안의 기체가 아직 그쪽으로 초음속이고, 압력이 그 기체에 미는 충격파가 끝까지 두 셀보다 더 상류로 움직였어야 함); `accept`로 인정하면 `run --strict`는 0으로 끝남 | `physics.<n>.subsonic_outflow.<b>.pressure` |
| `W-INFLOW-CLIPPED` | 실행: `clipped_inflow_edge_stages` > 0 | `physics.<n>.subsonic_inflow.<b>` |
| `W-LOW-MACH` | 가장 큰 유입 마하수가 0.2 미만(`supersonic_inflow`의 \|u\|/c, `subsonic_inflow`는 전압과 가장 낮은 `subsonic_outflow` 압력에서 구한 등엔트로피 M). 실행에서는 엔진 자신의 저마하 경고(끝에서 셀의 절반 넘게 마하 1e-8–0.2). 이 기법의 압력 오차는 마하수가 낮을수록 커짐. 유입이 없으면 내지 않음 | `physics.<n>` |
| `W-SHORT-END-TIME` | 단일 연구의 `end_time`이 영역의 긴 변을 유입 속도로(유입이 없으면 가장 큰 초기 \|u\| + c로) 한 번 지나는 시간보다 짧음 | `physics.<n>.end_time` |
| `W-NOT-STEADY` | 실행, 단일 연구: 마지막 1/8 걸음에서 가장 큰 `density_residual`에 마지막 속력으로 영역의 긴 변을 한 번 지나는 시간을 곱한 값이 마지막 밀도의 3 %를 넘음(모두 면적 가중 RMS). 마지막 상태가 아직 정상 해가 아님([정상에 이르렀는가](#정상에-이르렀는가)) | `physics.<n>.end_time` |
| `W-WEAK-SHOCK-LIMITER` | 기본 제한자와 약한 충격파: 두 초기 영역의 압력이 1.3 미만의 비로 다름(같은 압력은 접촉 불연속이라 경고하지 않음), 또는 `supersonic_inflow`가 옆의 초기 상태로 밀어 넣는 수직 충격파(유입 방향의 정확한 Riemann 문제)의 압력비가 1.3 미만. 정지 기체로 들어가는 마하 2처럼 강한 유입은 경고하지 않음. `initial_per_region`이면 유입은 격자에서 확인 | `physics.<n>.scheme.limiter` |

그 밖에 `E-UNIT-DIMENSION`, `E-DOMAIN`(γ ≤ 1, (0, 1] 밖의 Courant 수, 양이 아닌 밀도나 압력),
`E-KEY-UNKNOWN`, `E-VALUE`(엔진의 다른 거부, 엔진의 말 그대로, 그 말이 가리키는 경계의 경로에서: 이동 벡터로
모서리가 맞지 않는 주기 쌍은 `physics.<n>.periodic[i].translation`에서 거부), `E-SOLVE-STOPPED`(밀도나 압력이 0
이하가 되어 시각, 걸음, 단계, 셀 중심을 알림, `max_steps` 도달, 또는 무너진 유동; 부분 결과 없음)를 씁니다. 격자 뒤의 거부는
`simcase run`이 출력하는 대로 `<경로>: <메시지> (<코드>)`입니다. 검증에서 나오지 않았는데 실행이 낸 경고는 실행
뒤에 출력하며, `simcase run --strict`는 확인하지 않은 것이 하나라도 있으면 결과를 쓴 채 3으로 끝납니다.

**무너진 유동은 거부합니다.** 출구 가까이에 높은 혹이 있는 아음속 유로가 마하 115, 3.5e8 Pa의 답을 돌려준 일이 있습니다. 후류가
`subsonic_outflow`에 닿아 그곳으로 기체가 들어왔고, 그 경계는 압력만 고정합니다. 이제 그런 실행은 그 경계에서 `E-SOLVE-STOPPED`로 멈추고 무엇이, 언제, 어디서
무너졌는지 말합니다. 물체 뒤의 유로를 늘리거나, 어디서나 기체가 나가는 출구 압력을 주십시오. 규칙(압력이 아니라, 초기 상태와 유입이 주는 것에 견준 엔트로피와
전엔탈피)은 [엔진 문서](../galerkin/compressible_flow.md#정식화)에 있습니다. 전에는 그런 실행이 결과를 돌려줬습니다.

무작위로 만든 옳은 유동 1,304개(충격파관, 폭발, 쐐기, 계단, 모서리, 피스톤, 밀도가 다른 기체로 들어가는 흐름)에서 규칙이 거부한 것은 없습니다. 출구 가까이에
높은 혹이 있는 아음속 유로 120개에서는 66개를 거부했고 52개를 돌려줬습니다. 돌려준 답에는 전엔탈피가 주어진 값의 2배를 넘는 셀이 없어야 했으나 둘에
있었습니다(등록 후 미충족, 질량의 0.1 %와 0.3 %). 앞선 표본 54개에서는 셋이었고, 그중 하나의 최고 압력은 공급의 4.4배였습니다. 앞서 무너졌다가 가라앉아
뜨거운 셀이 몇 개만 남은 것이라, 규칙이 잡기에는 기체의 양이 적습니다. 다섯 모두 `W-OUTFLOW-BACKFLOW`와 `W-NOT-STEADY`를 받습니다. 두
경고가 함께 나오면 결과를 쓰지 마십시오.

**초음속 출구의 배압.** 초음속 기체가 떠나는 `subsonic_outflow`는 안쪽 상태의 수직 충격파 압력
`p (1 + 2 γ/(γ + 1) (M_n² − 1))`보다 높을 때만 압력을 적용합니다. 그 이하면 압력을 무시합니다
(`W-OUTFLOW-PRESSURE-IGNORED`, 문서와 엔진 계수에서). 그보다 높으면 엔진이 수직 충격파를 제 속도로 상류로
밀어 보냅니다. 6 bar(수직 충격파 압력 4.5 bar의 1.33배)의 마하 2 관(100 kPa, 300 K, 1 m × 0.25 m, h = 50 mm)은
2 ms 뒤 충격파가 x = 0.791 m(정확히 0.792 m)에 있고 경고가 없습니다. **카벙클 처방을 켜면 수직 충격파 압력의 약
1.03배까지는 처방의 HLLE가 충격파를 출구에 붙잡고 엔진은 아무것도 세지 않습니다**(엔진 문서의 한계). 검증은 초기
상태로 그 구간을 경고하며, 권고는 수직 충격파 압력의 1.03배보다 높은 압력, 또는 `scheme.carbuncle_remedy` false입니다.

## 비용

격자 뒤 첫 걸음 전에 걸음 수를 예측합니다. 출력 구간마다 구간 길이를 dt0 = C · min r_in / (|u| + c)로 나눕니다.
r_in은 각 삼각형의 내접원 반지름, |u| + c는 초기 상태의 값이며, 경계 상태(초음속 유입의 |u| + c, 아음속 유입의
추정 속도와 음속의 합)는 가장 작은 셀에서 셉니다. 예측은 `I-EXPLICIT-COST`(`study.time`, 단일 연구에서는
`physics.<n>.end_time`)로 알리며 작업량을 셀-걸음으로, 시간을 셀-걸음당 4.8e-6 s(엔진 문서의 R1)로 줍니다. 예측이
2e5걸음이나 2e8 셀-걸음을 넘으면 `W-EXPLICIT-COST`, `maximum_cell_steps`를 넘으면 실행을 시작할 수 있는 값을
대며 `E-EXPLICIT-COST`입니다. 요약에는 잰 걸음 수 대 예측의 비와 잰 셀-걸음당 초가 들어갑니다.

## 결과

`flow.compressible2d-result-v1`, 필드 배치 `compressible2d-p0-v1`.

- `fields.npz`: `node_coordinates`, `triangles`, `triangle_regions`, `centroid` (T, 2), `time` (K,), 남긴 시각마다
  삼각형별 `mass_density`, `pressure`, `temperature`, `mach_number` (K, T)와 `velocity` (K, T, 2), 그리고
  `density_residual` (걸음,) — 각 걸음 시작에서 d ρ/dt의 면적 가중 RMS. 배열은 등록부 이름을 씁니다. 엔진의
  `density`와 `cell_centroids`는 `mass_density`와 `centroid`로 저장합니다.
- 요약: `step_count`, `predicted_step_count`, `step_ratio`, `max_steps`, `seconds_per_cell_step`,
  `first_order_cell_stages`, `first_order_cells`, 오용 계수 넷과 `misuse_edge_stages_by_tag`,
  `misuse_in_last_interval`, 태그별 `boundary_impulse_per_depth`(N s/m), `minimum_mass_density`,
  `minimum_pressure`, `maximum_mach_number`, `density_residual_drop`(마지막 / 처음; 보고만 함).
- 태그의 `boundary_impulse_per_depth`는 `[x, y]`로, 그 모서리를 **바깥** 법선 방향으로 지나는 운동량 유속을 실행
  동안 시간 적분한 것, 곧 기체가 그곳에서 영역 밖으로 가져간 운동량입니다. 운동량이 나가는 방향으로 양(오른쪽
  초음속 출구에서 x > 0), 들어오는 곳에서 음(왼쪽 유입에서 x < 0)이고, 미끄럼 벽에서는 기체가 벽에 가하는 압력
  힘의 충격량(아래 벽에서 y < 0)이며 벽이 기체에 가하는 힘은 그 음수입니다.
- 포트: 삼각형별 압력과 온도(출력만).

### 정상에 이르렀는가

단일 연구는 `end_time`의 상태를 그대로 돌려줍니다. 전압력으로 미는 아음속 유로는 울리면서 천천히 빨라집니다. `end_time`이 영역을 두 번쯤 지나는 시간이면
질량 유속이 말없이 8–13 % 틀렸고, 그 두 배면 1–4 %, 네 배면 0.2 % 이하였습니다. 이제 실행이 끝에서 밀도가 얼마나 빨리 변하는지 보고 `W-NOT-STEADY`로 경고합니다. 무작위 아음속·초음속 실행 144개를
2.5배 넘게 더 돌린 것과 견주었더니, 5 % 넘게 틀린 52개 가운데 50개를 알렸고(나머지 둘은 6 % 틀림), 1 % 안인 77개 가운데 3개에서 울렸습니다. 흐름이 자리를 잡는 경우에는 `end_time`을 늘리면
경고가 사라집니다. 알린 62개 가운데 10개는 더 오래 돌려도 자리를 잡지 않았습니다. 그런 흐름에는 읽을 정상 답이 없습니다.

- 메시지는 가장 많이 움직인 벽이 마지막 한 번 지나는 동안 얼마나 움직였는지, 곧 그 벽의 평균 압력과 기체가 주는 힘의 앞뒤 값을 말합니다. 둘 가운데 큰 변화를 압력에 대한 비로(힘은 압력 × 벽 길이에 대한 비로) 함께 적습니다. 예제의 10° 쐐기를 35.5°로 세우면 바닥의
  압력이 2.3e5에서 3.6e5 Pa로 오르는 중에 끝납니다.
- 살펴볼지를 말할 뿐 얼마나 틀렸는지는 말하지 않습니다. 새로 돌린 120개에서 장이나 벽 압력이나 벽 힘이 5 % 넘게 틀린 33개를 모두 알렸고, 1 % 안인 66개 가운데 1개에서 울렸습니다. 벽에 남은
  오차는 대개 메시지가 말한 변화의 0.4–4배였고, 나중에 무너진 흐름 하나에서는 훨씬 컸습니다. 더 긴 `end_time`과 견주십시오.
- 쉬는 기체(마하 수의 RMS가 1e-6 이하)는 판정하지 않습니다. 비워지는 탱크처럼 멈추어 가는 흐름은 영역을 지나는 시간이 점점 길어져 어떤 `end_time`에서도 울릴 수 있습니다.
- 소용돌이를 흘리거나 진동하는 흐름은 정상이 되지 않으므로 어떤 `end_time`에서도 경고할 수 있습니다. 충격파관처럼 한 순간을 보려는 흐름도 경고합니다. 판정하지 않는
  과도 연구를 쓰거나 `"accept": {"W-NOT-STEADY": "<까닭>"}`으로 승인하십시오.
- **팽창 모서리 뒤에서는 벽 옆 셀의 마하수가 어떤 메시에서도 낮게 남습니다**(모서리에서 시작하는 수치 엔트로피 층). 4–25도의 무작위 모서리 60개를 영역 길이에 셀 12–30개로 풀었을 때 최대
  15 % 낮았고, 셀을 절반으로 줄여도 14.7 %가 12.8 %, 11.5 %가 11.8 %였습니다. 벽 압력은 최대 9 % 틀리지만 수렴합니다(8.8 %에서 2.7 %, 7.2 %에서 1.3 %). 그곳에서는 압력을 읽거나, 벽에서 셀 몇
  개 떨어진 곳의 마하수를 읽으십시오.

## 검증

코드보다 먼저 등록했습니다(관문은 그때 정했고, 코드 전에 수정안 하나). 시험:
`tests/simcase/test_compressible_flow2d.py`. 기본 선택(시험 75개)은 다른 스레드 하나짜리 실행 옆에서 스레드 하나로
42 s 걸렸습니다(2026-12-23). 쐐기 시험, 주입 셋, 그리고 기본 선택을 60 s 아래로 두려고 *사후*에 옮긴 붙잡힌 충격파·배압 검토
실행, K10의 두 실행, K12a, --strict 실행은 느린 시험입니다. 단위, 거부, 엔진 직접 호출과의 비교는 기본 선택에 남깁니다. Linux, Python 3.12.

| Id | 사례 | 관문 | 측정 |
|---|---|---|---|
| K1 | 채널과 주기 상자를 SI와 kPa, degC, kJ/(kg K), mm, ms로; K로 쓴 전압; `density` | 엔진의 SI 입력과 결과가 상대 1e-12 안에서 같음; 경로에서 `E-UNIT-DIMENSION`; 별칭 거부 | 충족 |
| K2 | 표에서 손으로 쓴 엔진 직접 호출과 종류의 격자에서 비교: (a) 쐐기, (b) 두 영역의 Sod, (c) 아음속 유입·유출과 미끄럼 벽의 마하 0.5 채널, (d) 주기 쌍 | ρ, u, v, p, 계수, 충격량, 걸음 수가 비트 단위로 같음 | 충족 |
| K3 | 1 m × 0.05 m 띠의 SI Sod(1 / 0.125 kg/m^3, 100 / 10 kPa, 정지), h = 10 mm, 0.632 ms, 정확한 Riemann 해와 비교 | L1 rel(ρ) ≤ 2.0e-2 | 6.5e-3: 충족 |
| K4 | 문서 격자(삼각형 4,713개)의 쐐기 예제, 엔진 문서의 척도 | p2/p1 평탄부가 1.7066의 0.3 % 안; 충격파 각이 39.31°의 1.0° 안; 계수 넷이 0; 경고 없음 | −2.5e-4; 39.82°; 0; 없음: 충족 |
| K5 | 격자와 엔진 호출 없이 적재 시 거부: 위의 `E-` 코드 셋; 빠지거나 겹치거나 모르는 경계; 모르는 키; 두 기체; 라이브러리 기체; 축대칭; γ = 1; Courant 0과 1.5; 점성 키 | 코드와 경로로 거부 | 충족 |
| K6 | 문서 하나씩: 유입 면의 초음속 유출에 아음속으로 들어옴, 자유류 압력의 아음속 유출이 초음속 출구, 기체가 들어오는 아음속 유출, 밀려나는 아음속 유입, 일부 모서리로 아음속으로 들어오는 초음속 유입 | 실행(표가 말하는 곳은 검증도)에서 맞는 경고; 쐐기, K2(c) 채널, Sod에서는 없음 | 충족 |
| K7 | `W-LOW-MACH` | 마하 0.15 채널은 경고; 마하 0.25와 Sod는 경고 없음 | 충족 |
| K8 | 비용 | 모든 관문 문서에 `I-EXPLICIT-COST`; 정한 `maximum_cell_steps`에서 `E-EXPLICIT-COST`; `max_steps` 도달은 `E-SOLVE-STOPPED`; 비를 보고 | 충족. 걸음 비: 쐐기 0.960(예측 0.9–1.1), Sod 1.77(1.5–1.8), 채널 1.00, 주기 상자 1.04. 쐐기의 비율 셀-걸음당 5.9e-6 s |
| K9 | 필드와 요약 | 저장한 배열이 결과와 같음; 요약의 계수가 엔진과 같음 | 충족 |
| K10 | 결정성 | 두 실행이 비트 단위로 같음 | 충족 |
| K11 | 쐐기 예제 단독, 스레드 하나 | ≤ 60 s | 네 번 실행에서 66.4–68.7 s, CPU 시간이 벽시계 시간과 같음(엔진 호출만 59.0 s): **등록했으나 미충족** |
| K12 | 종류의 대응에 넣은 결함: (a) 정압을 `total_pressure`로 넘김, (b) degC를 K로 읽음, (c) 맵 교환, (d) 요약에서 계수 하나 누락, (e) 영역 순서 뒤집기 | 각각 해당 관문이 찾음 | (a) K2(c) 비트 불일치, 입구 마하 0.413 대 0.500; (b) K1의 SI 입력이 다름; (c) Sod 비트 불일치, 쐐기는 첫 걸음 전에 거부(위쪽 면의 아음속 유입이 영역 밖을 향함); (d) 실행 시 `W-OUTFLOW-BACKFLOW` 없음; (e) Sod L1 0.99: 모두 찾음 |

**K11 미충족.** 등록은 삼각형 2,420개(2A/h²)와 12–27 s로 추정했습니다. 문서 메셔는 h = 25 mm에서 삼각형
4,713개를 만들고, 실행은 셀-걸음당 5.9e-6 s(등록의 비율 4.8e-6)로 2,405걸음이 걸려, 다른 코어에서 작업이 도는 이
기계에서 쐐기는 약 67 s입니다. 예제는 등록한 요소 크기와 끝 시각을 그대로 둡니다.

**1단계 검토**(배포 전; 각 시험은 고치기 전의 코드에서 실패함): K5에 면이나 태그 밖으로 나가는 `supersonic_inflow`의
거부(`E-INFLOW-DIRECTION`), 0 Pa 이하 압력의 경로별 거부, 통째로 다른 태그가 된 면에 준 조건의 거부, bar로 쓴
`total_pressure`를 더했습니다. `test_review_*`는 약한 충격파 경고가 약한 충격파를 요구함(정지 기체로 들어가는
마하 2: 없음, 마하 1.9 기체로: 경고, 같은 압력의 접촉: 없음), 카벙클 처방이 붙잡는 배압 구간(수직 충격파 압력의
1.00배와 1.02배에서 경고, 1.05배나 처방 없이는 없음), 6 bar의 마하 2 관(2 ms 뒤 충격파 0.791 m 대 0.792 m, 50 mm
셀 하나 안; 경고 없음), 명령줄에서 경로와 코드로 거부되는 틀린 주기 이동 벡터, 실행만 내는 `W-INFLOW-CLIPPED`에
`--strict`가 3으로 끝남을 확인합니다. A6은 엔진이 한 번만 도는지 확인합니다.

**등록이 열어 둔 선택**(관문은 바꾸지 않음):

- 저장 배열은 등록부 이름(`mass_density`, `centroid`)을 씁니다. 등록부에서 `density`는 거부되는 별칭입니다.
- 무차원 값은 문서에서 맨 JSON 숫자입니다(`"heat_capacity_ratio": 1.4`, `"courant_number": 0.5`).
- `W-INFLOW-SUBSONIC-EDGES`는 상태가 1e-3 c와 c 사이의 수직 속도로 들어오는 곳에서 경고합니다. 원방 면을 따라
  흐르는 초음속 상태(쐐기의 위쪽 면)는 엔진 문서처럼 경고하지 않습니다.
- `W-SHORT-END-TIME`은 단일 연구의 경고이며(과도 연구는 작성자가 고른 시각에서 끝남) 길이는 영역의 긴 변입니다.
- 목록 맵의 경로는 `physics.<n>.supersonic_outflow[i]`와 `physics.<n>.slip_wall[i]`입니다.
- `misuse_in_last_interval`: 남긴 마지막 두 시각의 엔진 태그별 계수(`misuse_edge_stages_by_tag_at_times`)를
  태그에 걸쳐 더해 비교합니다. 단일 연구는 구간 하나입니다. 두 번째 실행은 없습니다(등록의 직전 연구 시각까지의
  두 번째 실행은 배포 전에 바꿈).
- 단일 연구에는 `study.time`이 없으므로 비용 진단은 `physics.<n>.end_time`에 둡니다.
- 포트: 삼각형별 압력과 온도(공급자 표가 포트를 적어도 하나 요구함).

## 한계

- 비점성, 열량적으로 완전한 이상기체 하나, 평면 2D, 구성 요소 하나, 상수 초기·경계 값.
- 전역 시간 간격의 명시적 시간 전진: 정상 상태는 시간 전진으로만 얻습니다.
- 엔진의 한계가 그대로 적용됩니다. 아음속 조건은 소리를 반사하고, `SupersonicOutflow`는 기체가 들어오는 곳에서
  정확하지 않고, 기본 제한자는 약한 충격파에서 진동을 남기고, 저마하 보정이 없고, 카벙클 처방을 켜면 초음속
  출구의 수직 충격파 압력의 약 1.03배까지의 배압은 출구에 붙잡힙니다
  ([엔진 한계](../galerkin/compressible_flow.md#한계)).
- headless(Python과 명령줄; Studio는 실행하지 않음).
