# 상변화(`thermal.phase_change2d`)

[English](../../../../../packages/simcase/thermal_phase_change2d.md)

**한눈에**

- **하는 일:** [galerkin의 엔탈피법 상변화](../galerkin/phase_change.md)를 문서로 돌립니다. 직사각형 하나에서 재료 하나가
  녹거나 업니다: 고체·액체 열전도율과 열용량, 체적 잠열, 녹는점 또는 혼합 범위. 결과는 온도, 액체 비율, 엔탈피,
  저장 열의 잠열·현열 부분, 녹은 면적, 걸음마다의 열 수지입니다.
- **재료 영역:** 배경 재료와 feature가 있는 버전 1 구성 요소는 영역 여럿을 돌리며, 영역마다 녹는 재료이거나 녹지 않는
  고체입니다([재료 영역](#재료-영역)). 예를 들어 알루미늄 벽 안의 파라핀 판입니다.
- **headless:** Python과 CLI. Studio는 *Studio unsupported: thermal.phase_change2d is headless Python/CLI only*로
  거부합니다.
- **시간 걸음:** [다른 걸음으로 한 두 번째 풀이](#시간-단계-점검)가 판단합니다. 조용하다고 통과가 아닙니다: 셀 25개보다
  얕게 바뀐 영역(작은 상자, 얇은 층)이나 바뀌는 동안 연구 시각이 너무 적은 실행은 판정이 없고 실행 출력의
  `I-TIME-STEP-NO-VERDICT`가 그렇게 알립니다. 갑작스러운 벽 뒤에는 어림값이 낮습니다(2 %에서의 통과가 3 %쯤일 수
  있고, 어는 것은 오차의 0.6에서 0.9로 읽힘).
- **한계:** 평면 2D, 상수 열유속·대류·열원, 복사 없음. 엔진의 등록, 미충족 항목이 그대로 적용됩니다(아래
  [경계 위치 오차](#경계-위치-오차-메시와-시간-걸음)).

```json
{"openphysics": "0.3", "name": "Melting of a strip, Neumann's solution",
 "geometry": {"length_unit": "m", "depth": null, "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 0.01}},
 "materials": {"pcm": {"source": "the two-phase Neumann problem's nondimensional values (not a material)",
   "phase_change": {
     "solid":  {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": {"value": "1.5 J/(m^3 K)", "accept": {"W-MAGNITUDE": "nondimensional benchmark values"}}},
     "liquid": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": {"value": "1 J/(m^3 K)", "accept": {"W-MAGNITUDE": "nondimensional benchmark values"}}},
     "volumetric_latent_heat": {"value": "10 J/m^3", "accept": {"W-MAGNITUDE": "nondimensional benchmark values"}}, "melting_temperature": "273.15 K"}}},
 "physics": {"pc": {"type": "thermal.phase_change2d", "material": "pcm", "initial_temperature": "263.15 K",
   "prescribed_temperature": {"left": {"unit": "K", "values": [263.15, 283.15, 283.15, "..."]}}}},
 "mesh": {"subdivision_count": [400, 1]},
 "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.0003125, "..."]}}}
```

이것이 제공 예제 `phase_change_neumann_strip`입니다(`python -m simcase example phase_change_neumann_strip`). 두 상
Neumann 문제이며 0.25 s까지 칸 400개, 걸음 800개입니다.

## 문서

| 키 | 계약 |
|---|---|
| `geometry` | 균질 직사각형 하나: 평면 블록, 또는 재료와 feature가 없는 버전 1 `2d` 구성 요소. 배경 재료나 feature가 있는 구성 요소는 [영역 형식](#재료-영역)입니다. 축대칭 구성 요소는 거부합니다. |
| `mesh.subdivision_count` | `[nx, ny]`, 엔진이 검증된 구조 격자 `galerkin.rectangle_mesh`(1D 문제는 `ny = 1`인 띠) |
| `materials.<m>.phase_change` | `solid`와 `liquid`(각각 `thermal_conductivity`, `volumetric_heat_capacity`), `volumetric_latent_heat`(≥ 0), 그리고 `melting_temperature`(등온) 또는 `solidus_temperature`와 `liquidus_temperature`(solidus < liquidus) 중 하나. 이 종류만 읽습니다. |
| `materials.<m>.source` | 필수: physmat에 상변화 기록이 없으므로 작성자가 값과 출처를 줍니다. `physmat:` 이름은 거부합니다. |
| `physics.<n>.material` | 로컬 재료. [영역 형식](#재료-영역)은 대신 `background.material`과 feature 재료에서 재료를 받으며, 거기서는 이 키를 거부합니다. |
| `physics.<n>.initial_temperature` | 균일 |
| `physics.<n>.prescribed_temperature` | 변마다 상수, 또는 연구 시각마다 값 하나(`{"unit": "K", "values": [...]}`) |
| `physics.<n>.inward_heat_flux`, `convection` | 변마다 상수(`convection`: `heat_transfer_coefficient`, `ambient_temperature`) |
| `physics.<n>.heat_source_density` | 상수 |
| `physics.<n>.mass` | `"lumped"`(기본) 또는 `"consistent"`. consistent 질량은 날카로운 경계에서 진동합니다. |
| `physics.<n>.time_step_check` | `true` 또는 `false`: [시간 단계 점검](#시간-단계-점검), 기본으로 켜짐(스윕·맞춤·최적화·불확도 점에서는 기본으로 꺼짐) |
| `study` | `{"type": "transient", "time": ...}` |

이름이 없는 변은 단열입니다. 풀이 전에 이름을 밝혀 거부하는 것:
- 복사;
- physics 항목의 k나 c;
- 온도를 고정한 변의 열유속이나 대류;
- 등온 녹는점과 같은 초기·고정 온도. 엔진은 그런 절점을 고체로 시작하거나 엔탈피를 고정할 수 없습니다.

**상수 벽 온도와 다른 초기 온도**는 `thermal.transient2d`처럼 거부합니다("initial t0 mismatch (32 eps bound); no
projection"). 메시지는 연구 시각으로 만든, 대신 쓸 배열을 줍니다. 예: *write "left": {"unit": "K", "values":
[263.15, 283.15, 283.15]} (one value per study time)*. 그러면 벽이 t = 0에 계단처럼 바뀝니다.

수렴하지 않는 걸음은 `physics.<n>`에서 거부하며(`E-DOMAIN`), 그 걸음의 끝 시각, 번호, 엔진의 이유를 밝힙니다.

## 범위 경고

상변화 기록에는 그대로 두면 조용히 통과할 실수가 셋 있습니다. 각각은 거부가 아니라 경고입니다. 그래서 실제로
특이한 값은 다른 `W-MAGNITUDE`처럼 값 옆에서 인정합니다:
`{"value": "2e5 J/m^3", "accept": {"W-MAGNITUDE": "<이유>"}}`.
이 종류와 그 영역 형식, [`thermal.phase_change3d`](thermal_phase_change3d.md#범위-경고)는 기록 검사를 함께 쓰므로,
세 실수를 모두 각자의 경로에서 잡습니다:

| 값 | 경고 | 조건 |
|---|---|---|
| `phase_change.solid.volumetric_heat_capacity`, `phase_change.liquid.volumetric_heat_capacity` | `W-MAGNITUDE` | 1e5~1e7 J/(m³ K) 밖. 메시지는 질량당 값에 밀도를 곱하라고(ρ c_p) 제안합니다 |
| `phase_change.volumetric_latent_heat` | `W-MAGNITUDE` | 2e6~2e10 J/m³ 밖. 0(잠열 없음)은 통과합니다. 메시지는 ρ L을 제안합니다 |
| K나 mK로 쓴 모든 절대 온도: 녹는점, 고상선·액상선 온도, 초기 온도(균일하거나 영역마다), 고정 온도의 각 값(상수, 또는 연구 시각마다 주는 목록의 값 하나하나), 대류와 복사의 주변 온도 | `W-CELSIUS-AS-KELVIN` | 다른 온도와 상관없이 150 K 미만. 메시지는 그 값이 극저온이라고 알리고, °C로 쓰려던 값이 아닌지 확인하라고 합니다 |

비활성 영역은 검사하지 않습니다. 비활성 영역은 기체일 수 있기 때문입니다. `W-CELSIUS-AS-KELVIN`은 경로마다 하나만
냅니다. 문서 전체 규칙(150 K 미만인 값과 250 K 이상인 다른 값이 함께 있을 때)은 이 규칙이 경고한 경로에는 경고를
더하지 않습니다. 그 밖의 경로에서는 다른 종류에서처럼 적용되며, k(T) 표의 온도 축 같은 목록에도 적용됩니다
([목록](document_format.md#목록에서-k로-쓴-섭씨-값)). `volumetric_heat_capacity`의 공용 범위(1e3~1e7)가 이미 경고하는
곳에는 그 경고 하나만 남습니다. 물리 항목의 `accept`는 판독기의 경고처럼 이 경고들도 인정하지 않고,
`I-ACCEPT-UNUSED`로 알립니다. `--strict`에서는 열린 경고가 있으면 종료 코드가 3입니다.

이 범위의 근거는 한 출처가 아니라 크기의 자릿수입니다:

- 고체와 액체의 부피당 열용량은 약 4.4e5 J/(m³ K)(가장 낮은 금속인 세슘)에서 4.2e6 J/(m³ K)(물) 사이입니다.
  질량당 값 J/(kg K)는 2e4보다 작습니다. 공용 범위는 기체를 받으려고 1e3에서 시작하므로, 2000 J/(m³ K)인 왁스가
  그 범위를 통과했습니다.
- 부피당 융해 잠열은 약 3e7 J/m³(세슘)에서 약 1e10 J/m³(붕소) 사이입니다. 왁스와 염은 1e8~1e9이고 얼음은
  3.1e8입니다. 실제로 쓰는 두 경우가 2e6과 1e7 사이에 있습니다. 부피로 몇 퍼센트의 얼음을 품은 젖은 땅과 고체
  수소입니다. 그래서 하한은 1e7이 아니라 2e6입니다. 질량당 잠열은 왁스, 얼음, 리튬, LiF, 규소에서 2e6보다
  작습니다.

여전히 통과하고 잡히지 않는 것:

- 처음부터 끝까지 섭씨로 쓴 문서 가운데 값이 모두 150과 250 사이이거나 150 미만인 값이 없는 문서. 예를 들어
  180에서 시작해 307에서 녹는 염을 둘 다 K로 쓴 문서입니다;
- 붕소의 질량당 잠열(약 4.6e6 J/kg). 이 값은 부피당 범위 안에 있습니다.

기준은 코드보다 먼저 등록했습니다. `tests/simcase/test_phase_change_ranges.py`에서 확인합니다:

- R1: 밀도와 비열이 있는 physmat 재료 모두를, 그 표가 다루는 온도에서 봅니다. 고체와 액체 23종은
  1.62e6(주석)에서 4.20e6(물)이고, 범위 밖은 0개입니다. 기체인 건조 공기는 적어 두되 세지 않습니다.
- R1b: 실제 재료 17종의 표입니다. 값마다 출처가 있고, 찾은 경우에는 둘째 출처도 있습니다:
  - 재료는 세슘, 수은, 리튬, 칼륨, 갈륨, 파라핀 왁스, 얼음과 물, NaNO3, LiF, 규소, 텅스텐, 붕소, 질소, 아르곤,
    수소, 부피로 얼음 2 %를 품은 젖은 땅, 질량으로 왁스 10 %를 품은 벽판입니다;
  - 부피당 값은 경고가 0개입니다;
  - 질량당 값을 부피당 자리에 쓰면 붕소의 잠열만 빼고 모두 경고합니다.

  찾은 출처에 표로 나오지 않은 값이 하나 있습니다. 삼중점에서 고체 수소의 열용량입니다. 시험은 θ = 122 K인
  Debye T³ 법칙을 하한으로 쓰고, 그 값은 1.2e5 J/(m³ K)입니다.
- R2: 저장소의 상변화 문서를 모두 검증했습니다. 새 경고는 무차원 기준 문제 둘, 곧 Neumann 띠와 영역 형식의 접촉
  용융 문서의 잠열 10 J/m³뿐입니다. 일부러 정한 값이며, 배포 예제와 시험에서 값 옆에서 인정합니다.
- R3: 두 종류 모두에서, 범위마다 양쪽 끝을 포함해 실수를 잡습니다:
  - 2000 J/(m³ K)인 왁스;
  - 2e5 J/m³인 잠열;
  - 녹는점이 50 K이고 나머지는 섭씨인 문서;
  - 183에서 녹고 25에서 시작하며 히터가 220인 땜납을 모두 K로 쓴 문서. 250 K에 닿는 값이 없어도 시작 온도가
    경고합니다;
  - 두 규칙이 모두 걸리는 경로에서 경고가 정확히 하나인 경우.
- R4: 값 옆의 accept가 각 코드를 인정하면 `validate --strict`가 0으로 끝나고, 없으면 3으로 끝납니다. 경우는 잠열
  하나와, 바르게 쓴 질소 문서(63.151 K에서 녹고 60 K에서 시작)입니다.
## 결과

`thermal.phase_change2d-result-v1`, `summary.json`, `fields.npz`, `model.json`, `log.txt`로 저장합니다.

- 시각마다: 절점의 `temperature`, `liquid_fraction`, `volumetric_enthalpy`, 삼각형마다 `heat_flux`.
- `stored_heat_per_depth`(1ᵀ M H)를 `latent_heat_per_depth` = Σ wᵢ fᵢ L(w는 lumped 절점 가중치)과
  `sensible_heat_per_depth` = 나머지로 나눕니다.
- `melted_area` = Σ wᵢ fᵢ(m²), `melted_length` = 그 면적을 높이로 나눈 값. 녹은 길이는 y 변에 평행한 곧은 경계일
  때만 경계 위치이고, 그 밖에는 평균입니다.
- 걸음마다:
  - 엔진의 열률;
  - `heat_rate_imbalance_per_depth` = 저장 − 발생 − 반력 + 바깥 지정 + 바깥 대류. 요약은 걸음의 가장 큰 합계 열률에
    대한 가장 큰 상대값을 줍니다.
- 걸음마다 `iteration_count`.
- 요약의 재료 블록은 영역 이름을 키로 하며, 지금은 영역 `domain` 하나입니다.

**W-PHASE-STEP.** 한 걸음 안에서 절점의 5 %보다 많이 완전 고체에서 완전 액체로(또는 그 반대로) 바뀌면 결과에
`study.time`에서 경고 하나가 붙습니다. 가장 나쁜 걸음의 끝 시각과 비율, 5 %를 넘은 걸음 수를 밝힙니다. 예: *in the
step ending at 36000 s, 100 % of the nodes went from solid to liquid (or back) within the step (1 such step over 5 %);
the front position is resolved by the steps, not inside them; take smaller steps*. 열은 그래도 보존되지만(아래 D8),
저장한 두 시각 사이의 경계 위치는 보존되지 않습니다.

녹는 재료의 10 %보다 많이 한 걸음에 녹거나 얼 때도 같은 경고가 붙습니다. 여러 절점이 조금씩 녹으면 범위 전체를 건너가는 절점이 없기 때문입니다. 벽
뒤의 층이 한 걸음에 4 %에서 40 %까지 녹는데 결과는 57 %였고 아무 말이 없었습니다. 요약의 `phase_step`이 두 비율을 모두 줍니다. 무작위 띠와 층진 벽
719개를 따로 짠 유한 체적 풀이와 비교한 등록 측정에서, 녹은 비율이 10 % 넘게 틀린 4개를 모두, 5 % 넘게 틀린 30개 중 29개를 경고했습니다(기준: 놓침 10 % 이하).
이 몫은 재료 전체에 대한 값이라, 갓 녹기 시작한 얇은 층은 틀려도 말이 없을 수 있습니다. 독립 검토에서 경계 위치가 10 % 넘게 틀린 실행 20개 가운데
10개에 경고가 없었고 가장 큰 것은 43 % 틀렸습니다. 처음의 경계 위치를 쓰려면 첫 걸음들을 반으로 줄여 견주십시오.

**데우는 벽의 온도는 늦습니다.** 열유속, 대류, 열원을 받는 벽은 첫 절점이 다 녹을 때까지 녹는 온도에 머물지만, 실제 벽은 처음부터 따뜻해집니다. 늦는
양은 최대 약 q h/(2 k)입니다(k는 새 상의 값, h는 요소). 2 kW/m²를 받는 20 mm 파라핀(k = 0.15 W/(m K))에서 요소 2 mm면 12.7 K, 1 mm면 6.3 K, 0.5 mm면
3.0 K입니다. 경계가 나아가면 사라지며(그 실행의 끝에서 0.1 K) 경고는 없습니다. 초기의 벽 온도가 중요하면 q h/(2 k)가 충분히 작도록 그곳의 요소를 얇게 하세요.

### 시간 단계 점검

걸음이 둘 이상인 모든 실행은 이웃한 두 걸음씩 이어(걸음 수가 홀수이거나, 짝이 1.5배보다 더 다르거나, 처방 목록이
값을 건너뛰게 되면 모든 걸음을 반으로 나누어) 한 번 더 풀리고, 상이 바뀐 넓이를 견줍니다. [`thermal.phase_change3d`](thermal_phase_change3d.md#시간-단계-점검)의 점검이며,
두 형식 모두 부피 대신 깊이 1 m당 넓이, 사면체 대신 삼각형을 씁니다. 어림값 e가 가장 큰 바뀐 넓이의 2 %를 넘으면
`study.time`에서 `W-TIME-STEP`이 경고하고 균일 걸음 수를 줍니다. `I-TIME-STEP-NO-VERDICT`는 까닭을 줍니다(걸음 하나,
바뀐 것 없음, 녹는 넓이의 1 % 미만, 바뀌는 동안 견준 시각이 셋보다 적음, 바뀐 영역이 셀 25개보다 얕음), 어림값이 2 %를 넘으면 그 값과 걸음을 믿지 말라는 말도 줍니다. `time_step_check: false`는
`I-TIME-STEP-CHECK-OFF`와 함께 끕니다. 요약에 `time_step_check`가 생기고, 두 번째 풀이 전에 로그가 더하는 시간을
알립니다. `W-PHASE-STEP`은 그대로입니다. 검증은 3D 쪽에 있으며, 그 경우 10이 이 종류의 띠(셀 256개와 512개)입니다.

## 경계 위치 오차: 메시와 시간 걸음

고정 격자의 엔탈피법은 경계를 칸 단위로 옮깁니다. 비교할 때 경계가 칸 안 어디에 있느냐에 따라 오차가 달라지므로,
오차가 h와 함께 단조롭게 **줄지 않습니다**. galerkin은 다음 수렴 차수를 등록했으나 충족하지 못했습니다([그 검증](../galerkin/phase_change.md#검증)):

| 엔진 검사 | 결과 | 여기서의 뜻 |
|---|---|---|
| P1, P2: 한 상·두 상 Neumann, h와 dt를 함께 줄임 | 크기는 모두 통과, 쌍별 차수 0.789(녹은 길이), 0.789 또는 −0.15(온도 L2)가 0.8에 못 미침 | h를 반으로 해도 경계 오차가 반이 되지 않을 수 있음: 메시 하나가 아니라 둘을 비교 |
| P3: h를 고정하고 dt만 | 1차, 깨끗함(0.98, 1.00) | 고정 메시에서 시간 오차는 dt를 줄여 정리 |
| P6: 혼합 범위 | 폭 0.4 K가 녹은 길이를 1.32e-2 옮김 | 경계 위치 1 %가 중요하면 혼합 폭을 구동 온도차의 약 2 % 이하로 |
| P7: 일그러진 메시 | 녹은 길이 차수 −0.242 | 균일하지 않은 메시에서는 메시 둘로 경계를 확인 |

이 종류로 잰 값(아래 D2, 제공 문제, h와 dt를 함께 반으로, 0.25 s에서 비교):

| 칸 n (h) | 걸음 | 녹은 길이 오차 | 온도 오차 L2 | 절점 최대 | 벽 열 |
|---|---|---|---|---|---|
| 100 (40 mm) | 200 | 4.84e-3 | 1.88e-3 | 9.18e-3 | 1.61e-3 |
| 200 (20 mm) | 400 | 1.20e-2 | 5.95e-4 | 3.11e-3 | 8.41e-4 |
| 400 (10 mm) | 800 | 5.19e-3 | 3.18e-4 | 2.33e-3 | 4.41e-4 |

녹은 길이 오차는 P1, P2가 경고하듯 100칸에서 200칸으로 갈 때 커졌다가 400칸에서 다시 줄어듭니다. 온도와 벽 열
오차는 줄어듭니다. 이른 시각에는 t = 0의 벽 계단이 지배합니다: 400칸에서 녹은 길이 오차는 0.05, 0.1, 0.25 s에서
1.22e-3, 9.57e-3, 5.19e-3입니다.

## 검증(2026-12-22)

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

구현 전에 등록했고(등록과 수정 1, 2), 수정 3은 사후입니다. 시험은 `tests/simcase/test_thermal_phase_change2d.py`입니다.

| 검사 | 기준 | 잰 값 | |
|---|---|---|---|
| D1 문서 = 엔진, 서로 다른 k와 c 넷, 등온·혼합 | 상대 ≤ 1e-12 | 0.0(Linux에서 비트 동일) | 충족 |
| D1 결함 주입: 고체·액체 바꿈, k·c 바꿈 | D1이 실패 | 실패 | 충족 |
| D2 두 상 Neumann, 400칸, 800걸음, 0.25 s | 녹은 길이 ≤ 1e-2, L2 ≤ 5e-3, 최대 ≤ 2e-2, 벽 열 ≤ 1e-2 | 5.19e-3, 3.18e-4, 2.33e-3, 4.41e-4 | 충족 |
| D3 같은 문제를 mm, degC, ms, W/(cm K), MJ로 | 상대 ≤ 1e-12, 저장·읽기 같음 | 충족 | 충족 |
| D4 열: 걸음마다의 불균형, 누적 수지, 잠열 + 현열 = 저장 | ≤ 1e-12 | 가장 큰 걸음 불균형 7.7e-14 | 충족 |
| D5 L = 0, 같은 상, consistent 질량, `thermal.transient2d`와 비교 | ≤ 1e-10 | 충족 | 충족 |
| D6 풀이 전 이름을 밝힌 거부, 수렴하지 않는 걸음을 밝힘 | 목록대로 | 충족 | 충족 |
| D7 슬롯 표, Studio의 headless 거부 | 목록대로 | 충족 | 충족 |
| D8 열유속으로 데우는 띠, 녹는 범위 10 K 아래에서 10 K 위까지, 200걸음(등온) | 열 보존 ≤ 1e-12, 잠열 = L × 면적, W-PHASE-STEP 없음 | 충족 | 충족 |
| D8 같은 것을 한 걸음에(등온·혼합) | 잠열 = L × 면적, W-PHASE-STEP | 충족(잠열 1.2e-15) | 충족 |
| D8 한 걸음의 열 보존 | ≤ 1e-12 | 등록한 엔진에서 1.45e-11(등온), 1.77e-11(혼합); 엔진의 변 형식 전도로 6.6e-14(사후) | 등록한 엔진에서 **등록, 미충족**; 사후 충족 |
| D8 혼합 띠를 200걸음에 | 돌아감 | galerkin의 반복 상한 50회에서는 1980 s에서 끝나는 걸음이 멈췄음; 상한을 높인 뒤(사후) 수렴하고(한 걸음 최대 173회) 열을 2.3e-13까지 지킴 | 등록한 엔진에서 **등록, 미충족**; 사후 충족 |

한 걸음의 에너지 오차는 엔진의 Newton 정지 기준이 아니라 전도 항 K1 u의 반올림이었습니다(여기서 u는 약 2000 W/m).
galerkin은 이제 이 항을 변마다 계산하고, 한 걸음 실행은 두 OpenBLAS 커널에서 6.6e-14를 지킵니다. 등록한 방법이 실패한
뒤 엔진이 사후 채택했습니다([엔진 문서](../galerkin/phase_change.md#전도-합과-newton-실패) 참고).

혼합 띠 200걸음은 걸음이 아직 수렴하는 중에 galerkin의 Newton 반복 상한 50회에서 멈췄습니다. 경계 근처에서 선 탐색이
짧은 걸음을 받아들였고, 잔차는 반복마다 약 1 %씩 줄었습니다. 독립 검토도 같은 상한이 보통의 얼음 블록을 멈추게 하는 것을
찾았습니다. galerkin은 이제 반복 1000회에 자유 노드마다 8회를 더해 허용합니다(사후, 이 검사를 미충족으로 기록한 뒤). 이 띠는
수렴하고 열을 2.3e-13까지 지킵니다. 거의 모든 노드가 한 걸음에 녹는 범위를 지난다는 예전 설명은 수렴한 걸음에는 틀렸습니다.
그것은 한 반복 안의 시험 Newton 걸음에만 맞습니다([엔진 문서](../galerkin/phase_change.md#전도-합과-newton-실패)).

수정 3은 첫 실행 뒤의 사후 변경 두 가지를 적습니다:
- D3은 kJ 대신 MJ를 씁니다. 등록부가 이 물리량에 kJ를 받지 않기 때문입니다.
- D8 띠는 두 상 모두 k = 200 W/(m K), 0.1 m × 10 mm입니다. 처음 고른 k_l = 0.5 W/(m K), 1 mm 띠는 먼 끝이 녹지 않았고
  한 걸음에 수렴하지 않았습니다.

## 재료 영역

`background.material`과 재료가 있는 feature를 가진 버전 1 `2d` 구성 요소가 영역 형식입니다. 영역 메시 생성기의 메시에서
[`solve_phase_change_heat_regions`](../galerkin/phase_change.md)를 돌립니다. 영역마다 녹는 재료이거나 녹지 않는
고체입니다.

```json
{"openphysics": "0.3", "name": "Paraffin melting in an aluminium wall",
 "geometry": {"version": 1, "components": {"wall": {
   "dimension": "2d", "length_unit": "m", "depth": null,
   "domain": {"xmin": 0, "xmax": 0.03, "ymin": 0, "ymax": 0.01},
   "background": {"material": "aluminium"},
   "features": [{"name": "paraffin", "type": "rect", "x": 0.005, "y": 0.002, "w": 0.02, "h": 0.006,
                 "material": "paraffin"}]}}},
 "materials": {
   "aluminium": {"thermal_conductivity": "200 W/(m K)", "volumetric_heat_capacity": "2.4e6 J/(m^3 K)",
                 "source": "illustrative values for an aluminium alloy (not measured data)"},
   "paraffin": {"source": "illustrative values for a paraffin wax (not measured data)", "phase_change": {
     "solid":  {"thermal_conductivity": "0.24 W/(m K)", "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"},
     "liquid": {"thermal_conductivity": "0.15 W/(m K)", "volumetric_heat_capacity": "1.9e6 J/(m^3 K)"},
     "volumetric_latent_heat": "1.9e8 J/m^3", "solidus_temperature": "300 K", "liquidus_temperature": "302 K"}}},
 "physics": {"pc": {"type": "thermal.phase_change2d", "initial_temperature": "295 K",
                    "inward_heat_flux": {"left": "2000.0 W/m^2"}}},
 "mesh": {"element_size": "0.001 m"},
 "study": {"type": "transient", "time": {"unit": "s", "values": [0, 2.5, 5, "..."]}}}
```

이것이 제공 예제 `phase_change_paraffin_in_aluminium`입니다. 30 mm × 10 mm 알루미늄 벽 안의 20 mm × 6 mm 파라핀
판을 295 K에서 왼쪽으로 2 kW/m²로 가열합니다. 600 s까지 2.5 s 걸음 240개입니다. 값은 설명용이며 측정 자료가
아닙니다. 판의 약 34 %가 녹고, 스레드 하나로 약 3 s 걸립니다.

### 문서

| 키 | 계약 |
|---|---|
| `geometry` | 버전 1 `2d` 구성 요소 정확히 하나. `background.material`이 재료 이름을 줍니다. 빈(void) 배경은 거부합니다. 면 feature마다 재료가 필요하며, 빈 feature는 거부합니다. feature 종류와 finalize 방식은 영역 메시 생성기가 컴파일하는 것이고, `length_unit`과 `depth`는 다른 2D 종류와 같습니다. |
| `mesh` | `thermal.transient2d`처럼 `element_size`, `minimum_angle`, `controls`, feature별 `mesh_size`. `mesh.subdivision_count`는 거부합니다. |
| `materials.<m>` | **상변화 기록**(직사각형 형식과 같은 `phase_change`와 `source`. k는 상마다 상수 하나이며, 상별 k 표는 거부) 또는 **비활성 기록**(`thermal_conductivity`와 `volumetric_heat_capacity`). 비활성 k는 `temperature_table`일 수 있습니다: 엔진이 이를 정확히 적분하고 표 밖의 온도는 거부합니다. 두 형식을 모두 가진 기록이나 c가 없는 비활성 기록은 거부합니다. |
| `physics.<n>.material` | 거부: 영역의 재료는 geometry에서 옵니다. 이 키와 구성 요소의 `background.material` 두 곳에서 거부합니다. |
| `physics.<n>.initial_temperature` | 균일, 또는 영역마다 값 하나: `{"background": ..., "<feature 이름>": ...}`, 모든 영역을 밝힘. |
| `physics.<n>.prescribed_temperature` | 바깥 경계 이름(영역의 변, `outer` 같은 바깥 태그, 바깥 selection)에: 상수, 또는 연구 시각마다 값 하나. 이런 경계 둘에 걸친 절점(모서리, 한 변과 그 변의 selection)은 두 값이 모든 연구 시각에 같으면 그 값을 받고, 다르면 문서를 거부합니다(*already carries another temperature*). |
| `physics.<n>.inward_heat_flux`, `convection` | 바깥 경계 이름에 상수. |
| `physics.<n>.heat_source_density` | 영역 전체에 상수 하나. 영역별 값은 거부합니다. |
| `physics.<n>.mass` | `"lumped"`(기본) 또는 `"consistent"`. 영역이 공유하는 절점이 잠열을 가진 영역에 속하면 consistent 질량은 `physics.<n>.mass`에서 엔진의 이유와 함께 거부합니다. |
| `physics.<n>.time_step_check` | 직사각형 형식과 같이: 녹는 영역에 걸친 [시간 단계 점검](#시간-단계-점검) |

**영역별 시작.** 영역마다 값을 주면 각 절점의 미지수를 H̄ᵢ = Σ_r wᵢʳ H_r(T_r) / wᵢ로 바로 둡니다. wᵢʳ는 영역 r의
삼각형에서 온 절점의 집중 가중치이고, 각 영역은 자기 온도에 있습니다. 절점 값을 온도에서 정하지 않으므로, 영역이
공유하는 절점은 등온 평탄 구간에서 일부 녹은 채로 시작할 수 있습니다. 첫 시각의 결과 온도와 액체 비율은 그 H̄에 대한
절점 법칙의 값입니다. 비활성 영역의 H는 c (T − T_ref)이며, T_ref는 그 영역 자신의 초기 온도입니다. 한 영역의 값이
그 영역 자신의 등온 녹는점과 정확히 같으면, 영역 이름을 밝혀 거부합니다. 영역 자신의 초기 열은 그 영역이 공유하지 않는 절점에서만 확인할 수 있습니다: 공유 절점에서는
모든 영역이 온도 하나를 가지므로 시작이 거기서 영역 사이로 열 일부를 옮기고, 합계만 지켜집니다.

**시작 때의 벽.** 첫 시각에 고정 값은 경계 절점에 닿는 모든 영역의 시작 온도와 32 eps 안에서 같아야 합니다. 아니면
풀이 전에 문서를 거부합니다. 그 영역들이 한 온도에서 시작하면 메시지가 대신 쓸 시각별 배열을 줍니다. 서로 다른
온도에서 시작하면 시작 온도를 하나로 하라고 요청합니다.

**녹는점의 벽.** 어느 연구 시각에든 경계 절점에 닿는 영역의 등온 녹는점으로 고정한 벽은 풀이 전에 그 영역 이름을 밝혀
거부합니다: 그런 고정 절점은 엔탈피 하나로 정해지지 않습니다. 벽이 닿지 않는 영역은 묻지 않으므로, 알루미늄 위의 벽은
그 안에 든 왁스의 녹는점에 있어도 됩니다.

풀이 전에 이름을 밝혀 거부하는 것: 축대칭이나 3D 구성 요소, 구성 요소가 둘 이상인 것; 두 영역 사이의 경계면에 있는
경계 이름(*lies on an interface between two regions*: 경계면 데이터는 받지 않음); 알 수 없는 경계 이름; 메시 변이 없는 이름의 경계 데이터, 예컨대 빈 영역의 테두리가 없는 `outer`나 아무것도 고르지
않은 optional selection(*no mesh edge lies on*); 온도를
고정한 경계의 열유속이나 대류; 한 무리 안의 두 이름이 같은 메시 변에 있는 것, 예컨대 한 변과 그 변 전체나 일부를
고른 selection(*share mesh edges*: 열유속이나 대류가 두 번 작용함); 다른 이름이 온도를 고정한 변의 열유속이나
대류(*shares mesh edges with the prescribed-temperature boundary*); 영역을 빠뜨리거나 알 수 없는 영역을 밝힌 영역별 초기 온도; 복사, affine 초기 온도,
시간에 따라 바뀌는 열유속·대류·열원; `results.plots`. 직사각형 형식의 거부도 모두 적용됩니다.

메시가 있어야 하는 거부(녹는점의 벽, 변을 함께 쓰는 이름, 변이 없는 이름)는 메시를 만든 뒤 `run`이 합니다.
`simcase validate`는 이를 볼 수 없으므로 앞의 둘을 그 키에 `I-CHECKED-AT-RUN`으로 알리고, 종료 코드는 0 그대로입니다.

### 결과

`thermal.phase_change2d-regions-result-v1`(배치 `thermal-phase-change2d-regions-p1-nodes-v1`), `summary.json`,
`fields.npz`, `model.json`, `log.txt`로 저장합니다.

- 시각마다: 절점의 `temperature`, `liquid_fraction`, `volumetric_enthalpy`; 삼각형마다 `heat_flux`. 영역이 공유하는
  절점에서는 혼합 값입니다: 거기의 모든 영역이 온도 하나를 나눕니다.
- `triangle_regions`: 삼각형마다 영역 번호. 순서는 요약의 `mesh.regions`(feature 이름, 그다음 `background`)입니다.
- 시각과 영역마다(영역마다 열 하나): `latent_heat_per_depth` = Σᵢ wᵢʳ L_r f_r,ᵢ, `sensible_heat_per_depth` = 영역의
  저장 열에서 그것을 뺀 나머지, `melted_area` = Σᵢ wᵢʳ f_r,ᵢ. 둘의 합이 영역의 저장 열이고, `stored_heat_per_depth`는
  영역 전체의 합계입니다.
- 요약의 `regions` 블록은 영역 이름을 키로 합니다: 재료, `kind`(`phase_change` 또는 `inert`), 마지막 시각의 잠열·현열과
  녹은 면적, 상변화 값.
- 걸음의 열 흐름률, `heat_rate_imbalance_per_depth`, `iteration_count`는 직사각형 형식과 같습니다. 요약의 가장 큰
  상대 걸음 불균형은 걸음의 가장 큰 합 흐름률이나 영역 저장률로 나눕니다. 단열된 문서에서 한 영역에서 다른
  영역으로 흐르는 열은 모든 합 흐름률을 반올림 수준에 둡니다. 이 척도는 K2b 수지 검사가 처음에 그 척도로 실패한 뒤에
  정했습니다: 사후.
- W-PHASE-STEP은 직사각형 형식과 같고, 녹는 영역의 절점과 재료에서 셉니다.

### 영역 형식의 검증(2026-12-23)

종류의 영역 코드보다 먼저 등록함(등록과 그 수정 1). 테스트는 `tests/simcase/test_thermal_phase_change2d_regions.py`.
스레드 하나, OpenBLAS Haswell, SkylakeX, AVX-512 없는 방식.

| 검사 | 기준 | 측정 | |
|---|---|---|---|
| K1 제공 예제 = 테스트 자신의 값으로 부른 엔진, 문서의 메시에서 | 상대 ≤ 1e-12 | 0.0 (Linux에서 비트 단위로 같음) | 충족 |
| K2 접촉 녹음(기판 k 4, c 2, 300 K; PCM k_s 2, c_s 1.5, k_l 1, c_l 1, L 10, T_m 273.15 K, 263.15 K), 12 m × 0.03 m 띠에서 요소 0.015 m, 0.25 s까지 걸음 800개, 영역별 시작 | 경계 ≤ 1e-2, T_c ≤ 1e-2, L2 ≤ 5e-3, 최대 ≤ 2e-2 | 3.80e-3, 4.97e-5, 6.09e-5, 5.78e-4 (절점 4105개, 11 s) | 충족 |
| K2 거친 판: 높이 0.06 m 띠에서 요소 0.06 m, 걸음 200개 | 경계 ≤ 5e-2, T_c ≤ 2e-2, L2 ≤ 1e-2, 최대 ≤ 5e-2 | 1.24e-2, 1.14e-4, 1.86e-4, 1.44e-3 (절점 769개, 0.6 s) | 충족 |
| K2b (i) 공유 절점의 시작을 손으로 쓴 H̄와; 초기 저장 열을 Σ_r Σᵢ wᵢʳ H_r(T_r)와 | ≤ 1e-12 | 충족 | 충족 |
| K2b (ii) 절반 녹은 채 시작한 공유 절점(비율 0.5, PCM 시작은 H̄만으로 고름): H̄, 초기 열, 한 걸음의 수지, 공유하지 않는 절점에서 영역마다의 열 | ≤ 1e-12 | 충족; 공유 절점에서 기판에서 PCM으로 6.18e-3 J/m 옮겨짐(보고) | 충족 |
| K2b 주입: 같은 시작을 절점 온도만으로 다시 만든 것 | 전체 열 기준에 실패 | 실패 | 충족 |
| K3 영역마다 잠열 + 현열 = 저장 = 테스트에서 쓴 Σᵢ wᵢʳ H_r(Tᵢ); 영역의 합 = 합계; 걸음 수지 | ≤ 1e-12 | 가장 큰 걸음 불균형 6.4e-15; 합계 대비 영역 1.0e-15 | 충족 |
| K4 K1의 문서를 mm, degC, ms, W/(cm K), MJ로; 저장, 읽기, 다시 돌리기 | 상대 ≤ 1e-12 | 0.0 (비트 단위로 같음) | 충족 |
| K5 직사각형 형식은 그대로: D1–D8이 바뀌지 않고 통과, 직사각형 예제의 배열 이전과 이후 | 비트 단위로 같음 | 같음; 결과 형식 v1 | 충족 |
| K6 풀이 전, 코드와 경로를 가진 거부, 수정 A2의 벽 테스트 둘 포함 | 목록대로 | 충족 | 충족 |
| K7 스레드 하나에서 제공 예제 | < 60 s; 녹은 면적 단조; K3 | 3.2 s; 단조; 넣은 열이 1.5e-15 안으로 유지 | 충족 |
| K7b 슬롯 표, 단위 닫힘, Studio의 headless 거부, 기능 표, 제공자 목록 | 그 테스트들이 통과 | 충족 | 충족 |
| K8 세 커널 방식에서 모든 새 테스트 | 같은 판정 | 같은 판정; SkylakeX는 다른 둘과 유효 숫자 13번째 자리부터 다름(K2의 경계 3.799856775338807e-3과 …659e-3) | 충족 |

등록하지 않고 테스트와 함께 더한 것: K1을 실패시키는 결함 주입(두 영역의 재료를 바꿈), 그리고 K1처럼 엔진과 맞춰 본
두 번째 문서. 그 문서에는 시각별 벽 온도, 대류, 열원, 영역별 시작, 표로 준 k, 그리고 306 K 벽이 있습니다. galerkin의 예전
반복 상한 50회에서는 그 벽이 수렴하지 못해 299 K 벽을 썼습니다. 상한을 높이자 306 K 벽이 수렴하며(한 걸음 최대 63회),
시험하는 것은 이 벽입니다.

**예제의 설정은 반복 상한 때문에 실패한 실행 뒤에 골랐습니다.** galerkin의 예전 반복 상한 50회에서 첫 초안(20 kW/m², 10 s
걸음)은 20 s에 끝나는 걸음에서 멈췄습니다. 1 mm 메시에서 2 kW/m²로는 10 s 걸음이 160 s에서, 0.5 mm 메시의 5 s 걸음은
155 s에서 멈췄습니다. 상한을 높이자 이 실행들은 모두 수렴합니다: 한 걸음 최대 130, 82, 131회. 20 kW/m² 초안은 판 전체를
녹이므로, 제공 예제는 2 kW/m²와 2.5 s 걸음(많아야 17회)을 유지합니다.

### 영역 형식의 한계

- 경계면의 절점마다 온도 하나: 접촉 저항이 없고, 절점의 영역 몫이 섞입니다.
- 경계 데이터는 바깥 이름에만; 열원은 영역 전체에 하나; 상변화 기록에서 k는 상마다 상수.
- 등온 경계 근처의 걸음은 Newton 반복이 많이 필요할 수 있고, 메시가 촘촘할수록 더 그렇습니다. 엔진의 상한(1000회에 자유
  노드마다 8회)에 이른 걸음은 이름을 밝혀 거부합니다.
- 뒤의 feature에 완전히 덮인 feature는 삼각형이 없습니다. 실행 로그가 그 이름을 밝히며(*shapes fully covered by later
  shapes*) 다른 영역 종류와 같고, 경고 진단은 없습니다.
- Studio 화면, 축대칭 형식, physmat 상변화 기록이 없습니다. 3D는 [`thermal.phase_change3d`](thermal_phase_change3d.md)입니다.

## 한계

- 직사각형 형식은 직사각형 하나에 재료 하나를 받습니다. 재료가 여럿이면 [영역 형식](#재료-영역)을 씁니다.
- 평면만. 열유속·대류·열원은 상수이고, 고정 온도는 연구 시각마다 표본으로 줄 수 있습니다.
- 복사, 밀도 변화, 녹은 액체의 흐름, 과냉각, 부분적으로 녹은 초기 상태가 없습니다.
- 경계 위치 오차는 h에 대해 단조롭지 않습니다(위). consistent 질량은 날카로운 경계에서 진동합니다.
- 걸음은 요청한 대로이며 적응 걸음은 없습니다.
