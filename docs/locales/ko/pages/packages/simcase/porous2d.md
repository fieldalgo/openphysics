# 2D 다공성 매질: 다르시 유동과 Biot 압밀(`flow.darcy2d`, `flow.darcy_transient2d`, `mechanics.poroelasticity2d`)

[English](../../../../../packages/simcase/porous2d.md) | **한국어**

[문서 홈](../../index.md)

문서 종류 세 가지가 포화된 다공성 매질을 지나는 유동을 JSON 파일에서 풉니다. 모두 2D, 깊이 1 m당입니다.

| 형 | 엔진 |
|---|---|
| `flow.darcy2d` | 정상 다르시 유동, [`galerkin.porous_flow.solve_darcy`](../galerkin/porous_flow.md) |
| `flow.darcy_transient2d` | 저류가 있는 과도 다르시 유동, `solve_transient_darcy` |
| `mechanics.poroelasticity2d` | 평면 변형의 준정적 Biot 압밀, 완전 결합, [`galerkin.poroelasticity.solve_poroelasticity`](../galerkin/poroelasticity.md)(Taylor–Hood P2/P1) |

명령줄과 Python API로 실행합니다. Studio의 2D 물리 화면은 셋 모두를 고치고 실행합니다
([작업 공간](workspace.md#2d-화면의-다공성-매질)). 예제는 다음과 같습니다.
- [`porous_terzaghi_column.json`](../../../../../../examples/simcase/porous_terzaghi_column.json): Terzaghi 기둥.
- [`porous_sheet_pile_seepage.json`](../../../../../../examples/simcase/porous_sheet_pile_seepage.json): 널말뚝 아래
  침투. 유량이 Harr 닫힌 해보다 3% 적은 것은 예제의 널말뚝이 두께 0.2 m이고 Harr의 널말뚝은 두께가 없기 때문이며,
  해석기 오류가 아닙니다([검증](#검증) 참고).
- [`porous_drained_layer.json`](../../../../../../examples/simcase/porous_drained_layer.json): 윗면 압력이 표를 따라
  내려가는 배수층.
- [`porous_drained_layer_step.json`](../../../../../../examples/simcase/porous_drained_layer_step.json): 같은 층의 압력
  계단 응답.

## 형상과 메시

형식은 두 가지입니다.
- **직사각형:** `geometry.domain`과 `mesh.subdivision_count [nx, ny]`입니다. galerkin의 구조 격자로 나누고, 변은
  `left`, `right`, `bottom`, `top`입니다. 재료 물성은 모든 직사각형 문서처럼 물리 항목에 둡니다. `materials`는
  비워 둡니다.
- **버전 1 `2d` 구성 요소:** 영역, 구멍(`material: null`, 불투수이고 표면력이 없음), `boundary_tags`를 쓰고, 메시는
  `mesh.element_size`로 정합니다. 열 문서의 영역 메셔를 쓰며, 영역마다 `materials.<m>`에서 물성을 가져옵니다.
  segment 특징과 `boundary_tags`로 변의 일부에 이름을 붙입니다. 예를 들어 널말뚝 양쪽의 지표면입니다.

## 키

**재료 물성**(직사각형은 물리 항목에, 영역은 `materials.<m>`에):

| 키 | 형 | 형식 |
|---|---|---|
| `permeability` | 모두 | `"1e-12 m^2"`, 또는 대칭 텐서 `{"unit": "m^2", "values": [k_xx, k_yy, k_xy]}`(양의 정부호가 아니면 거부) |
| `dynamic_viscosity` | 모두 | `"0.001 Pa s"` |
| `fluid_mass_density` | 모두, 중력이 있을 때 | `"1000 kg/m^3"`(모든 재료에 주거나 하나도 주지 않음) |
| `storage_coefficient` | 과도, Biot | `"2e-8 1/Pa"`, `>= 0` |
| `youngs_modulus`, `poisson_ratio` | Biot | `"10 MPa"`, `0.25` |
| `biot_coefficient` | Biot | [0, 1] 범위의 수 |

**물리 키:**

| 키 | 형 | 형식 |
|---|---|---|
| `prescribed_pore_pressure` | 모두 | `{태그: 값}`, 배수 경계 |
| `inward_volumetric_flux` | 모두 | `{태그: 값}`, 몸체로 들어가는 쪽이 양수. 한 태그에 지정 압력을 함께 줄 수 없음. 옆변과 그 위의 선택처럼 메시 변을 공유하는 경계에 함께 줄 수 없음 |
| `fluid_source_density` | 모두 | `"1e-9 1/s"`, 또는 영역 문서에서 `{영역 또는 "background": 값}`(시간에 따라 일정) |
| `gravitational_acceleration` | 모두 | `["0 m/s^2", "-9.81 m/s^2"]`, 다르시 유속의 중력 항. `fluid_mass_density`가 필요함 |
| `element_order` | 다르시 형 | `1`(기본값) 또는 `2` |
| `initial_pore_pressure` | 과도, Biot | 상수, 기본값 `0 Pa` |
| `time_integration` | 과도, Biot | `"bdf2"`(기본값: 후진 오일러 한 단계 뒤 BDF2, 균일 격자. 단계 간격이 가장 큰 간격의 1e-12보다 더 벌어지는 연구 시각은 메싱 전에 여기서 거부) 또는 `"backward_euler"` |
| `prescribed_displacement` | Biot | `{태그: {"x": 값, "y": 값}}`, 태그마다 성분 하나 이상. 지지가 두 방향 이동과 회전을 모두 막아야 함 |
| `traction` | Biot | `{태그: {"x": 값, "y": 값}}`(전체 좌표 성분). 같은 태그가 지정한 성분에는 상수 0만 허용. 메시 변을 공유하는 경계에 함께 줄 수 없음 |
| `body_force_density` | Biot | `["0 N/m^3", "-18 kN/m^3"]` |
| `plane` | Biot | `"strain"`(기본값. 평면 응력과 축대칭 형식은 거부) |

과도 형에서 `값`은 상수이거나 **시간 표**입니다. 시간 표는 점 사이에서 선형이고 양 끝에서는 값을 유지합니다.

```json
{"waveform": "table", "time": {"unit": "s", "values": [0, 20]}, "values": {"unit": "kPa", "values": [10, 0]}}
```

정상 형은 표를 거부합니다. 태그가 없는 경계는 불투수이고, Biot에서는 표면력도 없습니다. 해석은 `flow.darcy2d`가
`{"type": "single"}`, 나머지 둘이 `{"type": "transient", "time": {"unit", "values"}}`입니다. 초기 상태는 모든 압력
자유도에서 상수 `initial_pore_pressure`입니다. 지정 경계는 첫 단계부터 자기 값을 씁니다.

## 결과

`run(doc)`가 돌려주는 결과의 `arrays()`는 `fields.npz`에 저장됩니다. 이름은 레지스트리 이름이고, 색인 0이 첫
시각입니다.
- `pore_pressure`: 압력 자유도에서의 `(nt, n)`. 절점 다음에 P2이면 `edges`의 중점이 옵니다.
- `darcy_velocity`: 삼각형 중심에서의 `(nt, M, 2)`.
- Biot는 추가로 다음을 담습니다.
  - `displacement`: P2 자유도에서의 `(nt, N+E, 2)`.
  - `effective_stress`, `total_stress`: [xx, yy, xy]로 놓인 `(nt, M, 3)`.
  - `volumetric_strain`, `fluid_content`: `(nt, M)`.
- `time`, `node_coordinates`, `triangles`, 그리고 영역 문서이면 `triangle_regions`.

정상 형에는 시간 축이 없습니다.

`summary.json`에는 다음이 들어갑니다.
- `outward_volumetric_flow_rate_per_depth`: `{태그: 이력}`, 몸체를 떠나는 쪽이 양수.
- `fluid_source_rate_per_depth`, `fluid_volume_per_depth`.
- `fluid_balance_residual`, 정상 형은 `balance_residual`.
- Biot는 추가로 다음을 담습니다.
  - `reaction_force_per_depth`, `applied_force_per_depth`: `{태그: (nt, 2)}`.
  - `mean_displacement`: `{태그: (nt, 2)}`, 태그의 변에 걸친 길이 가중 평균. 하중면의 침하는 y 성분에 음의 부호를
    붙인 값입니다.
  - 시각마다 `maximum_displacement`와 `force_balance_residual`.

## 걸음의 경고

과도 유형은 자기 이력에서 두 가지 오차를 봅니다. 배열은 바뀌지 않고, 다시 풀지도 않습니다. 경고를 판단했으면 물리 항목에 까닭을 적으세요:
`"accept": {"W-TIME-STEP": "only the end counts"}`.

- **`W-TIME-STEP`**(`study.time`): 걸음이 너무 깁니다. 움직인 유체의 부피와 압력(물체 전체의 제곱평균제곱근)의 오차를 이웃한 걸음의 변화율
  차로 어림합니다. 폭의 4 %를 넘으면 알리고, 어느 시각까지 틀렸는지 또는 마지막 시각도 틀렸는지와 권하는 걸음을 적습니다.
- **`I-SUDDEN-CHANGE`**(`study.time`): 갑작스러운 변화 바로 뒤의 첫 시각에서 압력만 틀렸으면 앞의 경고 대신 냅니다. 바로 작용하는 지정값이나 하중, 한 걸음에 폭의 절반
  넘게 변하는 표가 갑작스러운 변화입니다. 걸음을 줄여도 그 시각의 오차는 없어지지 않으므로 안내이며, `--strict`를 멈추지 않습니다. 얼마나 틀렸는지 적습니다.
- **`W-TRANSIENT-OVERSHOOT`**(`study.time`): 걸음이 너무 짧아 압력이 배수면의 요소를 건너가지 못합니다. 그 면 옆의 압력이 틀리고, 처음보다 높아지기도
  합니다. 메시지가 가장 짧은 첫 걸음 h²/(2c)와, 지금 걸음에 맞는 요소 높이를 적습니다. h는 면에 닿은 요소의 높이, c = k/(μ S′)이고,
  S′ = S + α²/M이며 M은 골격의 배수 일축 계수입니다(Darcy는 S).
  - Darcy: 압력이 초기값과 지정값의 폭을 2 % 넘게 벗어날 때입니다. 유입이나 원천이 있으면 아래쪽만, 빼는 것이 있으면 위쪽만 봅니다. 중력이 있고 영역마다
    유체 밀도가 다르면 보지 않습니다.
  - Biot: 압력이 스스로 오를 수 있으므로(Mandel–Cryer) 걸음과 그 걸음이 만든 압력 차로 어림합니다. 압력 차의 0.35/(1 + 5r)이고 r은 걸음을 h²/(2c)로
    나눈 값입니다. 8 %를 넘으면 알립니다.

`W-TIME-STEP`이 권하는 걸음은 배수면의 요소에 비해 너무 짧을 수 있습니다. 그때는 메시지가 요소도 줄이라고 적습니다. 걸음만 줄이면 `W-TRANSIENT-OVERSHOOT`가 이어서 납니다. 다른 문서 450개로 한 검토에서 찾은 한계입니다.

- `"bdf2"`에서 압력이 도중에 갑자기 떨어지면, 틀렸다고 말한 끝 시각이 너무 이를 수 있습니다. 182개 중 3개에서 그 뒤에 5.3~7.6 %가 남았습니다.
- 압력은 물체 전체로 판단합니다. 배수면 바로 옆에서는 압밀 20개 중 4개가 첫 시각에 아무 말 없이 4~14 % 틀렸고, 다음 시각부터는 4 % 안이었습니다.
- 경고가 없어도 걸음 때문에 4 %까지 틀릴 수 있고, 메시는 판단하지 않습니다.

## 검증

`tests/simcase/test_porous2d.py`입니다. 모든 관문은 종류를 쓰기 전에 등록했습니다(보완 1은 영역 메셔로 탐침한
뒤 K3를 고정했습니다).

| 관문 | 확인 | 한계 | 측정 |
|---|---|---|---|
| K1 | 같은 메시에서 문서 = 손으로 쓴 엔진 호출. 예제 넷, 그리고 재료 둘·텐서 투수율·중력·영역 원천·압력과 표면력 성분의 표·유입 유속·체적력·초기 압력을 담은 영역 문서 | 모든 배열이 가장 큰 크기의 1e-12 이내 | 충족. 배수층 표 경우(십진 수로 읽은 시각)를 빼면 바이트도 같음 |
| K2 | Terzaghi 문서 대 `refsol.poroelasticity`, T_v 0.1, 0.5 | p ≤ 3e-3 p0, `mean_displacement`로 본 침하 ≤ 1e-3 | 1.51e-3, 4.06e-4; 4.7e-4, 2.3e-4 |
| K3a | 널말뚝(두께 0.2 m, 요소 크기 0.5 m, P2) 대 Harr의 ½ (κ/μ) ρ g Δh | −4% ≤ q/q_Harr − 1 ≤ −2% | −2.99% |
| K3b | 요소 크기 1, 0.5, 0.25 m | 변화 ≤ 0.3%, 0.25 m가 K3a 범위 안 | −2.86%, −2.99%, −3.08% |
| K3c | 0.1 m 널말뚝 | \|오차\| ≤ 0.2 m의 0.65배 | 비 0.533 |
| K3d | 모든 K3 실행 | 유입 = 유출, 수지 ≤ 1e-10 | 충족 |
| K4 | 압력 계단 뒤 배수층 대 급수, c t/L² = 0.05, 0.2(P1, ny = 32) | ≤ 3e-3, 1.5e-3 | 3.0e-4, 2.8e-4 |
| K5 | 표는 선형이고 양 끝에서 유지, 상수 표는 상수와 같음 | 정확 | 충족 |
| K7 | 거부: 모르는 키, 메뉴에 없거나 빠진 단위, 잘못된 표, 정상 형의 표, 시각 없는 과도 해석, 비균일 격자의 BDF2, Biot의 `element_order`, 평면 응력, 빠지거나 범위를 벗어난 물성, 양의 정부호가 아닌 텐서, 한 태그의 압력과 유속, 모르는 경계 | 각각 코드와 함께 거부 | 충족 |
| K8 | 결정성: 한 프로세스에서 두 번, 새 프로세스에서 한 번 | `fields.npz`와 요약이 같음(시간 기록 제외) | 충족 |
| K9 | 모든 예제의 수지 | ≤ 1e-10 | 충족 |

K3 오차는 거의 다 널말뚝의 두께 0.2 m에서 옵니다. 0.1 m 널말뚝은 −1.6%를 줍니다. 폭을 120 m로 두 배 늘리면
0.02%만 움직입니다. **널말뚝에서는 적분만 수렴합니다.** 모서리가 오목해서 그곳의 압력 기울기가 특이하고, 끝의
국소 다르시 속도는 세분할수록 커집니다. 어떤 관문도 널말뚝 가까운 곳의 국소 속도를 읽지 않습니다.

주입한 결함 네 가지가 각각 관문을 실패시켰습니다.
- 표를 가장 가까운 표본으로 읽기(K5, K1).
- 변환기에서 중력 제거(K1).
- 투수율 비대각 성분 무시(K1).
- 표면력의 kPa를 Pa로 읽기(K2, 317배).

### 경고 없이 틀린 답 (2026-12-24)

무작위 문서 360개를 닫힌 해나 더 촘촘한 풀이와 견주니 172개가 어느 시각에서 5 % 넘게 틀렸고, 아무 말도 없었습니다. 나간 물은 최대 34 %, 침하는 17 %,
처음보다 높아진 압력은 51 %였습니다. 정상 유동은 80개 중 2개가 거친 메시에서 최대 6.6 % 틀렸습니다. 메시를 줄여 견주세요. 그래서 위의 경고를 등록하고, 16배 짧은 걸음과
견주어 새 문서로 판정했습니다.

| 기준 | 새 문서 354개: 한 층과 두 층, 중력·유입·원천이 있는 Darcy 유동, Biot 기둥, 두 층 Biot, 띠 기초 |
|---|---|
| 걸음 때문에 5 % 넘게 틀리면 반드시 `W-TIME-STEP` | 틀린 123개 모두 경고: 충족 |
| 압력이 가질 수 있는 값을 5 % 넘게 벗어나면 반드시 `W-TRANSIENT-OVERSHOOT`, Mandel 문제에서는 없음 | 벗어난 38개 모두 경고, Mandel은 조용함: 충족 |
| 앞의 시각만 틀렸다고 말한 문서의 끝이 맞음 | 146개 중 146: 충족 |
| 1 % 이내의 문서 가운데 긴 걸음 경고 5 % 이하 | **등록·미충족**: 64개 중 11. 갑작스러운 변화 뒤 첫 시각과 경계값이 꺾이는 곳에서 어림이 너무 큽니다 |
| 적어 준 걸음이면 5 % 이내 | **등록·미충족**: 236개 중 225. 나머지 11개는 새로 생긴 맨 첫 시각만 5~14 % 틀리고, 문서의 원래 시각에서는 0.2 % 이내입니다 |
| 적어 준 첫 걸음이면 벗어남이 5 % 이하 | **등록·미충족**: 52개 중 51, 하나는 8 % |
| 더하는 시간이 풀이의 10 % 이하 | 삼각형 10,000~160,000개에서 0.1~1.4 %, 아주 작은 메시에서 최대 10 %: 충족 |

`I-SUDDEN-CHANGE`는 검토 뒤에 더했고(post hoc), 같은 문서 264개를 다시 돌렸습니다. 43개에서 났고, 그 문서들은 다른 모든 시각에서 3.8 % 이내였습니다. 권한 걸음으로 다시 푼
137개 중 16개가 긴 걸음을 다시 경고했고(검토에서는 58개 중 26개), 36개는 요소를 그대로 두었기 때문에 `W-TRANSIENT-OVERSHOOT`가 났습니다.

한도는 다른 문서로 정했습니다. 헛경고를 고치려던 나중의 변경 하나는 틀린 54개 중 2개를 놓쳐 되돌렸습니다.

## 한계

- 평면 변형과 평면 유동만 다루며, 깊이 1 m당입니다. 축대칭 형식과 3D는 없습니다.
- 물성은 영역마다 상수이고, 포화된 단상만 다룹니다.
- 원천 밀도는 시간에 따라 일정합니다.
- 떨어진 덩어리는 저마다 압력의 기준이 있어야 하고, 다공탄성에서는 지지도 있어야 합니다. 없는 덩어리가 있으면 그 이름을 알려 주며 `physics.<이름>`에서 문서를
  거부합니다.
- 초기 상태는 상수 압력 하나입니다. 변위 초기 상태는 문서 키가 아닙니다(엔진의 `initial_displacement`는 API
  전용).
- 엔진의 한계가 그대로 적용됩니다. 특히 배수면 옆에서 h²/(4c)보다 훨씬 짧은 첫 단계는 비배수 압력을 넘어서며, [알려 줍니다](#걸음의-경고).
  [다공 탄성 한계](../galerkin/poroelasticity.md#한계와-지침)를 보십시오.

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.
