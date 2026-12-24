# 3D 상변화(`thermal.phase_change3d`)

[English](../../../../../packages/simcase/thermal_phase_change3d.md)

**한눈에**

- **하는 일:** [galerkin의 3D 엔탈피법 상변화](../galerkin/phase_change3d.md)를 `3d` 구성 요소 하나가 있는 형식 0.3
  문서로 돌립니다. 영역마다 녹는 재료(고체·액체 k와 c, 체적 잠열, 녹는점 또는 혼합 범위)이거나 녹지 않는 고체입니다.
  결과는 절점의 온도·액체 비율·엔탈피, 사면체마다의 열유속, 엔진의 열 흐름률, 저장 열, 그리고 영역마다의 잠열·현열
  부분과 녹은 부피입니다.
- **형상과 경계:** [`thermal.transient3d`](thermal_transient3d.md)와 같습니다: 슬래브 `layers` 하나뿐인 구성 요소는
  `meshine.extrude` 경로, 그 밖에는 `build_mesh3d`이며 경계 이름도 같습니다.
- **headless:** Python과 CLI. Studio는 *Studio unsupported: thermal.phase_change3d is headless Python/CLI only*로
  거부합니다.
- **한계:** P1만; 상수 열유속·대류·복사·열원; 엔진은 `box_mesh`와 사상 팔분체 메시에서만 검증되었고, 이 종류는 엔진의
  무거운 단계를 다시 돌리지 않습니다([한계](#한계)).

```json
{"openphysics": "0.3", "name": "k1_core_in_block",
 "geometry": {"version": 1, "components": {"c": {"dimension": "3d", "length_unit": "mm",
   "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
   "background": {"material": "block"},
   "features": [{"name": "core", "type": "box", "xmin": 3, "xmax": 7, "ymin": 3, "ymax": 7, "zmin": 3, "zmax": 7,
                 "material": "pcm"}]}}},
 "materials": {
   "block": {"thermal_conductivity": "20 W/(m K)", "volumetric_heat_capacity": "2.4e6 J/(m^3 K)"},
   "pcm": {"source": "illustrative values for the test (not a material)", "phase_change": {
     "solid": {"thermal_conductivity": "0.4 W/(m K)", "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"},
     "liquid": {"thermal_conductivity": "0.2 W/(m K)", "volumetric_heat_capacity": "2.2e6 J/(m^3 K)"},
     "volumetric_latent_heat": "1.5e8 J/m^3", "melting_temperature": "310 K"}}},
 "physics": {"pc": {"type": "thermal.phase_change3d",
   "initial_temperature": {"background": "305 K", "core": "300 K"},
   "prescribed_temperature": {"x0": {"unit": "K", "values": [305.0, 308.25, 312.0, 316.25, 321.0, 326.25, 332.0,
                                                              338.25, 345.0, 352.25, 360.0]}},
   "convection": {"x1": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "290 K"}},
   "radiation": {"z1": {"emissivity": 0.8, "ambient_temperature": "280 K"}},
   "inward_heat_flux": {"y0": "2e4 W/m^2"},
   "heat_source_density": "2e5 W/m^3"}},
 "study": {"type": "transient", "time": {"unit": "s", "values": [0, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200]}},
 "mesh": {"element_size": "2 mm"}}
```

이것이 [검증](#검증)의 K1입니다: 녹지 않는 블록 안의 녹는 심(`build_mesh3d` 경로, 절점 369개, 사면체 1,260개)이며,
study 시각마다의 벽 온도, 대류, 복사, 열유속, 열원이 있습니다. 한 스레드에서 1초쯤 걸립니다(`python -m simcase run
k1.json`). summary의 `mesh_route`가 경로를 밝힙니다: `"extrude"`, 또는 `build_mesh3d` 경로이면 `"meshloom"`.

```python
from simcase import Document, run
result = run(Document.load("k1.json"))
a = result.arrays()                 # fields.npz의 배열: a["temperature"] (Nt, N) K, a["melted_volume"] (Nt, R) m^3
result.save("out/")                 # summary.json, fields.npz, model.json, log.txt
```

## 문서

| 키 | 계약 |
|---|---|
| `geometry` | 버전 1 `3d` 구성 요소 하나, [`thermal.transient3d`](thermal_transient3d.md)가 받는 대로: 슬래브 `layers` feature 하나뿐이면 `meshine.extrude`(태그 `left`, `right`, `bottom`, `top`, `z0`, `z1`), 그 밖에는 `build_mesh3d`(태그 `x0`–`z1`, 부품 이름, feature id, 선택). `2d`나 축대칭 구성 요소는 거부합니다(*is three-dimensional: give one 3d component*). |
| `mesh.element_size` | 필수. `mesh.element_order` 2는 거부합니다: 엔진이 P1입니다. |
| `materials.<m>` | 영역마다의 재료는 **상변화 기록**(`phase_change`: `solid`와 `liquid`의 k와 c, `volumetric_latent_heat` ≥ 0, 그리고 `melting_temperature` 또는 `solidus_temperature` < `liquidus_temperature` 중 하나, 그리고 기록의 `source`; [`thermal.phase_change2d`](thermal_phase_change2d.md#문서)가 받는 대로) 또는 **녹지 않는 기록**(`thermal_conductivity`, 상수 또는 [온도 표](thermal_conductivity_table.md), 그리고 `volumetric_heat_capacity`)입니다. 기록은 2D 영역 형식의 재료로 엔진에 넘어갑니다. |
| `physics.<n>.initial_temperature` | 균일한 K 하나, 또는 모든 영역을 이름으로 든 `{영역: K}`. 영역마다 값을 주면 각 절점은 엔진이 받는 대로 그 영역들 값의 혼합 엔탈피에서 시작합니다. |
| `physics.<n>.prescribed_temperature` | `{경계: 값}`: 상수, 또는 study 시각마다 값 하나(`{"unit": "K", "values": [...]}`). 상수는 경계가 닿는 모든 영역의 초기 온도와 같아야 합니다. 뜨거운 벽은 초기 온도에서 시작하는 시각별 값으로 써서 첫 걸음에 올라가게 합니다. 엔진은 값을 study 시각에서만 묻고, 다른 시각에는 이 종류의 콜백이 예외를 냅니다. |
| `physics.<n>.inward_heat_flux`, `convection`, `radiation` | 경계마다 상수, `thermal.transient3d`가 받는 대로(`radiation`: `emissivity`는 [0, 1], `ambient_temperature` > 0 K). 그 밖의 외부 면은 단열입니다. |
| `physics.<n>.heat_source_density` | 상수 W/m³ 하나. |
| `physics.<n>.mass` | `"lumped"`(기본) 또는 `"consistent"`; consistent는 모든 영역에 잠열과 혼합 범위가 없을 때만. |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, 시각 200개까지(`MAXIMUM_TIMES`). 모든 시각을 저장합니다. |

엔진의 `preconditioner`, `monitor`, `stored_steps`는 드러내지 않으며 엔진의 기본값을 씁니다.

**거부**는 모두 경로와 코드가 있는 `DocumentError`입니다:

- 이름으로, slot보다 먼저(`E-CONTRACT`): `heat_source_window`, `natural_convection`, `enclosure_radiation`; `type`이
  있는 `initial_temperature`; `2d`나 축대칭 구성 요소; 항목 위의 `thermal_conductivity`나 `volumetric_heat_capacity`;
  객체로 준 `heat_source_density`(*one constant*); `results.plots: true`; `mesh.element_order` 2. 형식 0.3이 아니면
  `E-FORMAT`입니다.
- 값으로, 메시 생성 전(공유 읽기가 먼저 거부하지 않으면 `E-CONTRACT`): 녹는 형식이 없거나 둘 다 있는 상변화 기록,
  또는 `solidus_temperature` ≥ `liquidus_temperature`; 두 형식 어느 것도 아니거나 속성이 빠진 영역 재료
  (`thermal.transient3d`의 말로); 잠열이나 혼합 범위가 있는데 `mass: "consistent"`(`physics.<n>.mass`에서);
  모르는 영역을 들거나 영역을 빠뜨린 영역별 `initial_temperature`; 시각 200개
  초과. 음수 `volumetric_latent_heat`, [0, 1] 밖의 `emissivity`, 0 K 이하의 주위·초기 온도는 읽기의 양 범위가 먼저
  `E-DOMAIN`으로 거부합니다.
- 메시 생성 후, 풀이 전(`E-CONTRACT`): 면을 하나도 고르지 않는 경계 이름; 시각 × (절점 + 3 × 사면체)로 센 저장 값이
  20,000,000개 초과(온도 이력과 열유속); 복사하는 절점의 0 K 이하 온도; 경계가 닿는 영역의 초기 온도와(32 eps를
  넘게) 다른 상수 `prescribed_temperature`, 대신 쓸 배열과 함께(*initial t0 mismatch*); 경계가 닿는 영역의 재료의
  등온 녹는점과 같은 고정값(알루미늄 위의 벽은 왁스 절점에 닿지 않는 한 왁스의 녹는점이어도 받습니다). 메시 생성기
  자신의 한도(`mesh.element_count_limit`)는 그 코드로 구성 요소에서 거부합니다. 엔진의 그 밖의 `ValueError`(내부 절점 고정,
  k(T) 표를 벗어나는 온도)는 엔진의 문장을 그대로 담아 `physics.<n>`에서 `E-CONTRACT`입니다.
- 풀이 중: 수렴하지 않은 걸음(`PhaseChange3DConvergenceError`)은 `study.time`에서 `E-SOLVE`이며, 시간 인덱스, 시각,
  엔진의 이유를 알립니다.

명령줄에서 `simcase run`은 실행 중에 난 거부를 실행 전에 찾은 거부와 같이 출력합니다: 코드와 경로(`error E-CONTRACT
at physics.<n>.prescribed_temperature.<b>`), 그리고 메시지. 종료 상태는 1입니다.

## 범위 경고

상변화 기록에는 그대로 두면 조용히 통과할 실수가 셋 있습니다. 각각은 거부가 아니라 경고입니다. 그래서 실제로
특이한 값은 다른 `W-MAGNITUDE`처럼 값 옆에서 인정합니다:
`{"value": "2e5 J/m^3", "accept": {"W-MAGNITUDE": "<이유>"}}`.
이 종류와 [`thermal.phase_change2d`](thermal_phase_change2d.md#범위-경고), 그 영역 형식은 기록 검사를 함께 쓰므로,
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

`thermal.phase_change3d-result-v1`, 배치 `thermal-phase-change3d-p1-node-tet-regions-v1`, `summary.json`,
`fields.npz`, `model.json`, `log.txt`로 저장합니다.

- 구조: `node_coordinates` (N, 3) m, `tetrahedra`, `tetrahedron_regions`(summary의 `mesh.regions` 순서), `time`.
- 시각마다: 절점의 `temperature`, `liquid_fraction`, `volumetric_enthalpy`; 사면체 중심의 `heat_flux` (Nt, T, 3)
  W/m², 엔진의 `heat_flux(i)`.
- 절점의 걸음 흐름률 (Nt − 1, N) W: `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate`,
  `heat_storage_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate`,
  `outward_radiative_heat_rate`(복사가 없으면 0).
- 걸음마다: `heat_rate_imbalance`(엔진의 `heat_imbalance`) = Σ 저장 − Σ 생성 − Σ 반력 + Σ 밖으로 고정 + Σ 밖으로 대류
  + Σ 밖으로 복사, 그리고 그 여섯 흐름률의 절점 값 절댓값의 합 `heat_rate_magnitude`; `iteration_count`,
  `linear_iterations`, `inexact_directions`.
- 시각마다 `stored_heat` J. 시각과 영역마다 (Nt, R): `latent_heat` = Σᵢ wᵢʳ L_r f_r,ᵢ(wʳ는 영역 r 사면체의 집중 절점
  부피 V/4), `sensible_heat` = 그 영역의 저장 열에서 그것을 뺀 값, `melted_volume` = Σᵢ wᵢʳ f_r,ᵢ m³(녹지 않는
  영역은 0). 영역에 대한 합이 `stored_heat`입니다.
- 엔탈피 기준은 엔진의 것입니다: 녹는 영역은 고상선(등온이면 녹는점)의 고체에서, 녹지 않는 영역은 자기 초기
  온도에서 H = 0.
- 시각마다: `heat_gained` = `stored_heat` − 첫 시각의 `stored_heat`(`final`에도), 그리고 `melted_share`, 녹는
  영역의 녹은 부피를 그 부피로 나눈 값(녹는 영역마다 그 `regions` 항목에도). 어는 실행에서는 이 비율이 줄어듭니다.
- `heat_step_share`: `{"share", "step", "time"}`, 상변화가 있는 실행의 열 걸음 비율 S, 그것을 지닌 걸음과 그 끝
  시각([S 읽기](#s-읽기)); 상변화가 없는 실행에서는 null.
- summary는 영역 표(재료, `phase_change` 또는 `inert`, 부피, 마지막 시각의 잠열·현열·녹은 부피), 걸음마다의 합,
  열 수지 식과 잠열·녹음의 정의를 말로, 그리고 조건이 없는 경계 `insulated`를 줍니다.
- 엔진이 주면 summary에 `temperature_bounds`도 있습니다: 엔진의 `lower`, `upper`(K, 시작·고정·주위 온도의 범위),
  `lower_checked`, `upper_checked`, `minimum`, `maximum`, `causes`(목록), 그리고 `{"node", "time_index", "time"}`
  형태의 `minimum_at`과 `maximum_at`(time은 s, `time[time_index]`). 유한하지 않은 실수는 `null`로 씁니다.
  `fields.npz`와 결과 형식은 그대로입니다.

**경고와 알림.**

- `physics.<n>`에서 `W-PHASE-BOUNDS`, 엔진의 `PhaseChange3DBoundWarning`마다 하나씩 그 문장으로: 열원이나 열유속이
  열을 더하거나 빼지 않는 쪽에서 풀이 온도가 시작·고정·주위 온도의 범위를 벗어났습니다. 문장은 해당하는 원인을
  밝힙니다(`obtuse` 둔각 이면각, h dx/k > 1인 `convection`, `consistent mass`). 거부가 아니라 경고이며, 평범한
  실행에서도 나올 수 있습니다: 두 경로의 메시는 엔진의 Kuhn `box_mesh`가 아니어서 둔각만으로도 온도가 한계를 넘을 수
  있습니다. 엔진의 경고는 Python 경고로 다시 내지 않으며, 풀이의 다른 경고는 다시 냅니다. 항목의 `accept`가
  `W-PHASE-BOUNDS`를 들지 않으면 `run --strict`는 3으로 끝납니다.
- `W-PHASE-INEXACT`: 어떤 걸음이 부정확한 Newton 방향을 썼을 때(엔진의 `DIRECT_FALLBACK_NODES` 자유 절점보다 큰
  문제에서 받아들여지지 않은 반복 풀이). 개수와 걸음을 알립니다.
- 어떤 영역이 어느 시각에 녹아 있으면 `physics.<n>`에서 `I-PHASE-CONDUCTION-ONLY`([아래](#전도만)).
- 상변화가 있는 실행(녹는 영역의 어떤 절점이 액체 비율을 바꿈)에서 `study.time`에 `I-PHASE-HEAT-STEP`: S, 그 걸음과
  끝 시각, S가 무엇인지; 한계도 판정도 없습니다([S 읽기](#s-읽기)). 같은 줄이 로그에도 있습니다.
- 실행 동안 어느 절점도 액체 비율을 바꾸지 않는 녹는 영역마다 `physics.<n>`에서 `I-PHASE-NOT-REACHED`: 그 영역의
  가장 높은 절점 온도를 고상선과(액체로 시작하는 영역이면 가장 낮은 온도를 액상선과) 견줍니다. 녹는 범위 안에서
  시작해 움직이지 않는 영역에는 액체 비율과 온도를 들어 부분적으로 녹은 채로 남는다고 알립니다.
- 단열 경계마다 `I-DEFAULT-BOUNDARY`, 걸음 크기가 여럿이면 `I-STEP-SIZES`, `thermal.transient3d`와 같이.
- 물리 항목의 `accept`는 실행의 경고를 인정하며, `--strict`에서도 그렇습니다. 이 종류는 걸음 크기 경고를 내지
  않으므로(2D 종류에 있는 `W-PHASE-STEP`이 없음) 그것의 `accept`는 `I-ACCEPT-UNUSED`를 줍니다.

**저장 열과 얻은 열.** `stored_heat`는 엔진의 엔탈피 기준(녹는 영역은 고상선의 고체, 녹지 않는 영역은 자기
시작에서 H = 0)에서 잰 값이어서 넣은 에너지가 아닙니다: 고상선 아래에서 시작하는 축열기는 저장 열이 음수입니다.
첫 시각 뒤로 넣은 열은 `heat_gained`입니다. 아래의 왁스 정육면체에서 마지막 `stored_heat`는 755 J, `heat_gained`는
4,211 J입니다. 처음부터 뜨거운 값으로 고정하는 벽은 초기 온도에서 시작하는 시각별 값으로 쓰며, 벽 절점의 열은 첫
걸음부터 셉니다.

<a id="전도만"></a>**전도만.** 녹은 부분은 전도만으로 모형화하며 액체는 흐르지 않습니다. 옆이나 아래에서 가열한 녹은
부분은 자연 대류로 결과보다 몇 배 빨리 녹을 수 있고, 위에서 가열한 녹은 부분은 정지해 있어 잘 기술됩니다. 재료에
점성이나 팽창 계수가 없어 이 종류는 Rayleigh 수를 만들지 않으며, 어떤 영역이 녹는 모든 실행에서
`I-PHASE-CONDUCTION-ONLY`가 이를 알립니다.

<a id="s-읽기"></a>**S 읽기.** 걸음 n에서 절점이 옮긴 열은 dq_n = Σᵢ wᵢ |Hᵢ[n] − Hᵢ[n−1]|이며, wᵢ는 집중 절점 부피,
H는 체적 엔탈피입니다; S = max_n dq_n / Σ_n dq_n, 가장 큰 걸음의 비율입니다. 한 걸음이 열을 다 옮기면 S는 1.00이며,
S가 클수록 첫 걸음들이 답을 더 크게 좌우합니다. S는 **오차 추정이 아닙니다**: 녹는 칸이 적은 실행은 걸음과
상관없이 S가 크고, 열유속이나 경사로 구동하는 실행은 S가 작아도 틀릴 수 있습니다. 걸음을 판단하려면 걸음을 두 배로
다시 돌려 녹은 부피를 비교하세요. 아래 표는 각 실행의 S를 주며, 이 부분의 기준을 등록한 뒤에 S 읽기를 돕기 위해
잰 값이고 문턱이 아닙니다. 전체 저장 열은 쓰지 않습니다: 단열된 덩어리는 안에서 열이 움직여도 그 값을 그대로
지킵니다.

**걸음과 칸 고르기.** 이 종류는 걸음 크기 경고를 내지 않습니다: 한 걸음 안에 녹는 절점의 비율은 시간 오차가 아니라
메시를 따르므로 쓰지 않습니다. 걸음은 처음 읽는 출력 시각보다 짧게, 그 전에 적어도 스무 걸음쯤 되게 고르고, 칸은
녹는 깊이마다 여러 개가 되게 고르세요: 독립적인 읽기의 왁스 막대에서 8 mm 칸은 경계 위치에 −10 %, 4 mm는 −4.5 %,
2 mm는 −2.6 %, 1.5 mm는 −1.7 %를 주었습니다. 녹은 부피는 첫 걸음부터, 녹는점 위로 고정한 벽 옆의 반 칸을 셉니다. 160 ×
40 × 40 mm 왁스 축열기(40 × 40 mm 끝면에 첫 걸음부터 343 K 벽, 다른 면에 h = 5 W/(m² K), 295 K에서; 재기 위해 값
한도를 풂)에서 잰 녹은 부피(m³):

| 칸 | 걸음 | 1 h | 3 h | 10 h | 실행의 S |
|---|---|---|---|---|---|
| 4 mm(절점 5,329개) | 3600 s | 6.571e-6 | 9.684e-6 | 1.0404e-5 | 0.652 |
| 4 mm | 90 s(3 h까지) / 200 s | 8.262e-6 / 8.189e-6 | 1.0141e-5 / 1.0127e-5 | – / 1.0411e-5 | 0.209 / 0.242 |
| 2 mm(절점 33,022개) | 3600 s | 6.197e-6 | 9.481e-6 | 1.0434e-5 | 0.636 |
| 2 mm | 90 s(3 h까지) / 200 s | 8.095e-6 / 8.016e-6 | 1.0124e-5 / 1.0105e-5 | – / 1.0441e-5 | 0.151 / 0.196 |

4 mm에서 1 h의 90 s 걸음과 비교하면: 1 h 한 걸음은 −20.5 %(S = 1.00), 360 s 열 걸음은 −2.2 %(8.080e-6 m³, S = 0.368), 200 s 18걸음은
−0.9 %(S = 0.312)입니다. S는 각 실행의 마지막 시각까지의 값이며, S 열은 기준을 등록한 뒤에 S 읽기를 위해 잰 것이고
문턱이 아닙니다. 상수 열유속 축열기는 재지 않았습니다. 90 s 걸음을 고정하고 칸을 반으로 줄이면 1 h 부피가 −2.0 % 달라집니다. 20 %는 메시가 아니라 첫 긴
걸음에서 생기며, 그 걸음에 고체는 녹지 않고 데워집니다.

**풀이 시간**(한 스레드, 대략의 안내; 절점 × 걸음): 위의 K1 문서, 369 × 10, 1초쯤; K3 (a) 막대, 1,625 × 150, 3초쯤;
K10 (a) 막대, 861 × 10, 1초 미만; 한 면을 가열한 2.5 mm의 40 mm 왁스 정육면체, 5,082 × 120, 66초쯤.

## 검증

기준은 이 종류의 코드보다 먼저, 수정 하나와 함께 2026-12-24에 등록했습니다. 테스트는
`tests/simcase/test_phase_change3d_kind.py`. Linux, Python 3.12, 한 스레드, OpenBLAS SkylakeX와 Haswell: 두 커널
모두에서 충족해야 충족입니다. 두 커널의 판정은 같고, 잰 값이 다르면 둘 다 적습니다(SkylakeX 먼저). 충족한 기준은
등록 문턱으로 단언하고, 놓친 기준의 등록부에 오른 기준은 그 테스트(느림)가 계산·출력·기록하며, 문턱이 아니라
잰 값을 단언합니다.

| 기준 | 경우 | 문턱 | 잰 값 | 판정 |
|---|---|---|---|---|
| K1 일치 | 위 문서, 그리고 같은 블록과 심을 둘 다 녹지 않게 하고 `mass: "consistent"`로 한 것을, 같은 절점과 사면체 위에서 평면으로 찾은 면으로 부른 `solve_phase_change_heat_3d`와 | 모든 배열이 비트까지 같음 | 두 실행 모두 배열 24개가 같음 | 충족 |
| K2 (a), (b), (c) | 단열된 10 mm 상자, extrude 경로, 절점 39개, Q = 1e5 W/m³, 290 K에서 액체까지 40걸음; 등온과 1 K 범위 | 얻은 저장 열 ≤ V Q t의 1e-11; 시작 ≤ 1e-12; 평균 T가 역 그래프에서 1e-9 K 안 | 1.0e-15; 5.3e-16; 0과 1.7e-13 K | 충족 |
| K2 잠열 + 현열 | K2와 같음 | = 저장 열, 상대 ≤ 1e-12 | 0 | 충족 |
| K2 액체 비율, 1 K 범위 | K2와 같음 | 평균 f가 f(H̄)에서 1e-9 안 | 0 | 충족 |
| K2 액체 비율, 등온 | K2와 같음 | 평균 f가 f(H̄)에서 1e-9 안 | 엔진 `3bc187cb6`에서 3.3e-16; `7590188d35`에서는 H̄ = L 정확히인 t = 1200 s에서 0.179와 0.333이었음: 엔진이 등온 평탄부 밖에서 f를 반올림했고, 이제 엔진에서 고침(f를 H에서 읽음) | 충족 |
| K3 (a) | 두 상 Neumann 막대 0.1 × 0.005 × 0.005 m, extrude 경로, n = 64(절점 1,625개, 사면체 6,144개), 시각 151개; brentq로 λ = 0.446973; 반무한 비율 3.4e-10 | 275, 488.9, 763.9, 1100 s에서 e_s ≤ 3e-2 | 1.27e-2 | 충족 |
| K3 (b) | (a)와 같이, n = 128 | e_s ≤ 1.5e-2 | 풀이 전에 거부: 151 × (10,449 + 3 × 49,152) = 23,843,655개 저장 값, 한도 20,000,000 초과 | **등록, 미충족**: 돌릴 수 없음 |
| K3 (c) | (b)와 같음 | 1100 s의 온도 L2 ≤ (T_w − T_m)의 1e-2 | (b)처럼 거부 | **등록, 미충족**: 돌릴 수 없음 |
| K3 (e) | (a)와 (b) | e_s(128) < e_s(64) | (b)처럼 거부 | **등록, 미충족**: 돌릴 수 없음 |
| K3 (f) | 같은 막대를 `build_mesh3d` 경로의 상자로, 1.5625 mm(절점 1,862개, 사면체 5,924개) | e_s ≤ 3e-2 | 1.02e-2 | 충족 |
| K4 (i), (ii), 누적 | K1, K2(둘 다), K3 (a), 저장된 흐름률에서 | 걸음마다 (i) ≤ 1e-12, (ii) ≤ `heat_rate_magnitude`의 1e-10; 누적 ≤ 1e-10 | 많아야 2.5e-17; 2.3e-13; 6.3e-14 | 충족 |
| K5 영역 | K1 | 녹지 않는 영역의 잠열과 녹은 부피 0, 녹지 않는 사면체에만 닿는 절점에서 f = 0; Σ_r(잠열 + 현열) = 저장 열과 영역 부피 ≤ 1e-12 | 0, 0, 0; 9.9e-17과 2.0e-16; 0 | 충족 |
| K6 저장 파일 | `python -m simcase run`으로 돌린 K1 | 파일 넷; `fields.npz` = 결과, 비트까지; 모든 배열이 레지스트리 양이거나 구조 | 충족 | 충족 |
| K7 거부 | "거부"의 항목마다; 엔진의 내부 절점·표 거부; 반복 한 번 상한; 메시 생성 후: 값 한도, 메시 생성기의 사면체 한도, 면이 없는 선택, 엔진의 `ValueError`, 수렴 오류, 시작과 다른 상수 벽; 그 벽의 `simcase run`; 부분 결과가 있는 오류; 알루미늄 위에서 왁스의 녹는점인 벽, 그리고 왁스에 닿는 같은 벽 | 경로와 코드; 항목에서 `E-CONTRACT`; 시간 인덱스가 있는 `E-SOLVE`; 메시 생성 후의 거부마다 그 경로에서 코드; CLI가 `error E-CONTRACT at physics.pc.prescribed_temperature.x0`를 출력하고 1로 끝남; 부분 결과의 출력은 그대로; 알루미늄 위의 벽은 받고 왁스 위는 거부 | 충족(코드는 위에 적은 대로) | 충족 |
| K8 경고 | 강제한 부정확 방향; K1의 단열 면 | 강제할 때만 `W-PHASE-INEXACT`; y1과 z0에 `I-DEFAULT-BOUNDARY` | 충족 | 충족 |
| K10 (a) 한계 경고 | 엔진의 경우 W6을 문서로: 8 × 8 × 40 mm 막대, extrude 경로, 2 mm, k 0.55 W/(m K), c 4e6 J/(m³ K), 293.15 K, z0를 293.15 K로 고정, `top`(엔진의 y1)에 393.15 K로 대류 5000 W/(m² K), 시각 0, 1, …, 10 s | 모든 `W-PHASE-BOUNDS`가 엔진의 문장; `temperature_bounds` = 엔진의 것(실수는 비트까지), 시각 = `time[time index]`; `causes`에 `convection`, maximum > upper = 393.15 K | 등록대로: 문장 같음, 실수 비트까지, 시각 맞음; 원인 `obtuse`와 `convection`; 28.48 K 위 | 충족 |
| K10 (a) 개수 | 위와 같음 | 위쪽에서 `W-PHASE-BOUNDS` 정확히 하나 | 둘: 위쪽(28.48 K 위)과 아래쪽(시간 인덱스 5에서 293.15 K보다 5.9e-3 K 아래), 이 메시에서 엔진 자신이 그렇게 경고함 | **등록, 미충족**([한계](#한계) 참조) |
| K10 (b) | K1(두 실행), K2(둘), K3 (a) | 이 종류의 개수 = 엔진을 직접 부른 개수, 기대값 0 | 모든 경우에서 0 = 0 | 충족 |
| K10 (c) | K10 (a), 그리고 `UserWarning`도 내도록 바꾼 엔진 | `PhaseChange3DBoundWarning`이 `run()` 밖으로 나가지 않음; 다른 경고는 범주·문장·파일 그대로 나감 | 나가지 않음; 다른 것은 나감 | 충족 |
| K10 (d) | `simcase run --strict`로 돌린 K10 (a) | 종료 3; `W-PHASE-BOUNDS`에 `accept`를 주면 0 | 3; 0 | 충족 |
| K10 (a)의 K6 | 저장한 K10 (a) 실행 | `summary.json`이 `json.loads`로 읽히고 `temperature_bounds`가 있음 | 충족 | 충족 |
| K16 녹는 범위에 닿지 않음 | 녹는점을 600 K로 한 K3 막대; K3 (a) | `physics.pc`에 `I-PHASE-NOT-REACHED` 한 번, 가장 높은 온도와 600 K를 밝힘; K3 (a)에는 없음 | 한 번(283.15 K 대 600 K); 없음 | 충족 |
| K17 열 걸음 비율 | K1, K2, K3 (a), 왁스 정육면체, K10; 한 걸음의 K2; 400 K 알루미늄 옆 326 K 왁스의 단열 덩어리, 1800 s를 1, 3, 5, 10걸음; 데운 뒤 식힌 K3 막대(40걸음, 21번째 시각부터 벽이 263.15 K로 돌아감) | S, 그 걸음과 시각 = `fields.npz`(`volumetric_enthalpy`와 집중 부피)에서 구한 것, 정확히; 상변화가 있으면 알림 한 번, K10에서는 없고 null; 한 걸음이면 S = 1.0; 단열 덩어리에서 S가 정의됨; 데운 뒤 식히면 S ≤ 1 | 모든 실행에서 같음; K1 0.125(걸음 10), K2 0.025, K3 (a) 0.030, 정육면체 0.175(걸음 1), 각각 한 번; K10 없음, null; 1.0; 덩어리 1.0, 0.665, 0.546, 0.416(저장 열은 1e-14 J 움직임); 데운 뒤 식힘 0.138 | 충족 |
| K11 걸음 크기 경고 없음 | 테스트의 모든 실행, 한 면을 가열한 40 mm 왁스 정육면체(절점 5,082개, 90 s 120걸음)와 1 h 걸음의 160 mm 축열기 포함; `W-PHASE-STEP`의 `accept`; 축열기 표 | `W-PHASE-STEP` 없음; `I-ACCEPT-UNUSED`; 두 언어의 쪽에 표 | 없음(이 변경 전 정육면체는 8.85 %, 5,082개 중 벽 절점 450개); `physics.pc.accept.W-PHASE-STEP`에 `I-ACCEPT-UNUSED`; 두 쪽에 표 | 충족 |
| K12 얻은 열 | 왁스 정육면체; K1도 | `heat_gained` = Σ Δt × (생성 + 반력 − 밖으로)가 Σ Δt × `heat_rate_magnitude`의 1e-10 안, 그리고 = stored_heat[−1] − stored_heat[0] 정확히 | 정육면체: 4,211.08 J(저장 열 755.08 J), 3.8e-16, 정확; K1: 144.28 J, 6.3e-14, 정확 | 충족 |
| K13 녹은 비율 | K1(녹지 않는 블록과 녹는 심), K2 | = 녹는 영역의 녹은 부피를 그 부피로 나눈 값, 정확히, 전체와 영역마다; K2의 마지막 시각에 1; 처음에 0 | 같음; 녹지 않는 영역에는 비율 없음; 1.0과 0.0 | 충족 |
| K14 전도만 | 왁스 정육면체, K3 (a); 고상선에 닿지 않는 상자; 녹지 않는 consistent 질량 K1 | 앞의 둘에서 `physics.pc`에 `I-PHASE-CONDUCTION-ONLY` 한 번, 나머지에는 없음 | 한 번, 한 번; 없음, 없음 | 충족 |
| K9 저장소 | slot 표, 단위·레지스트리 테스트, 규칙·사전 점검 | 통과 | 통과 | 충족 |

**K3 (b), (c), (e)의 사후 결과.** 값 한도를 푼 임시 실행(테스트가 아님)에서 n = 128 막대는 e_s = 9.45e-3, 온도 L2
(T_w − T_m)의 2.22e-3, e_s(128) < e_s(64) = 1.27e-2를 두 커널 모두에서 주며, 한 스레드에서 70초쯤 걸립니다. 이 수는
보고만 합니다: 등록한 한도는 열유속을 세므로, 등록한 경우는 한도를 넘습니다.

**주입.** 하나씩 이 종류에 손으로 넣고 빠른 단계 전체를 돌렸습니다:

| # | 넣은 오류 | 등록 | 그때 실패한 것 |
|---|---|---|---|
| 1 | 고체·액체 k를 바꿈 | K3 (a), K1 | K1, K3 (a) |
| 2 | 잠열을 밀도 1000으로 나눔 | K2, K1 | K1, K2, K3 (a) |
| 3 | 시각마다의 벽 값을 study 시각 하나만큼 밀어 냄 | K1 | K1 |
| 4 | 대류 주위 온도를 초기 온도에서 가져옴 | K1, K4 | K1(K4는 아님) |
| 5 | 복사 면을 버림 | K1, K4 | K1(K4는 아님) |
| 6 | 영역별 배열의 영역 순서를 뒤집음 | K5 | K5, K1 |
| 7 | `heat_flux` 부호를 뒤집음 | K1 | K1 |
| 8 | 저장 흐름률에서 밖으로 나가는 복사 흐름률을 뺌 | K4 | K4, K1 |
| 9 | `W-PHASE-STEP` 비율 0.5 | K8 | 규칙과 함께 없어짐: 이 종류는 `W-PHASE-STEP`을 내지 않음(K11) |
| 10 | `mass: "consistent"`를 lumped로 넘김 | K1(consistent 실행) | K1(consistent 실행) |
| 11 | 절점 필드에서 시각 0을 버림 | K6, K2 | K6, K2, K1 |
| 12 | 영역별 초기 온도를 다른 영역에 줌 | K1 | K1, K4, K5, K6 |
| 13 | 수렴 오류를 그냥 `ValueError`로 잡음 | K7 | K7 |
| 14 | 시각·값 한도를 하나 틀리게 | K7 | K7 |
| 15 | `W-PHASE-INEXACT`를 내지 않음 | K8 | K8 |
| 16 | 값 개수에서 `heat_flux`를 뺌 | K7 | K7 |
| 17 | 한계 경고를 버림 | K10 (a) | K10 (a), (c), (d) |
| 18 | 풀이의 경고를 모두 삼킴 | K10 (c) | K10 (c), (a), (d) |
| 19 | `minimum_at`의 시각을 `time[i + 1]`로 | K10 (a) | K10 (a) |
| 20 | `--strict`가 `W-PHASE-BOUNDS`를 무시(흉내: `--strict`에는 코드를 뺄 따로의 목록이 없으므로, 이 종류가 진단을 이미 인정된 것으로 씀) | K10 (d) | K10 (d) |

| 21 | 옛 `W-PHASE-STEP` 규칙을 남김 | K11(왁스 정육면체) | K11 |
| 24 | CLI가 코드 없이 메시지만 출력 | K7 CLI 테스트 | K7 CLI 테스트 |
| 25 | 벽 불일치를 엔진에 맡김 | K7(코드와 경로) | K7 |
| 26 | `heat_gained`를 stored_heat[−1]로 | K12 | K12 |
| 27 | `melted_share`를 녹는 영역이 아니라 모든 영역으로 | K13(K1의 두 영역) | K13 |
| 28 | 녹지 않는 영역뿐인 실행에서 알림을 냄 | K14 | K14 |
| 29 | 녹는점 규칙을 모든 경계에 | K7(알루미늄 위의 벽) | K7 |

| 34 | 녹는 영역에 `I-PHASE-NOT-REACHED` | K16(K3 (a)) | K16 |
| 35 | 첫 걸음 뒤의 걸음만으로 S | K17(한 걸음) | K17 |
| 36 | 부호 있는 합으로 S | K17(데운 뒤 식힘) | K17: 그 실행의 S를 `fields.npz`와 견줌(부호 있는 0.345 대 0.138); 그 실행에서 S ≤ 1 검사만으로는 잡지 못함 |
| 37 | 몸 전체의 저장 열로 S | K17(단열 덩어리) | K17 |

주입 30–33은 철회한 걸음 경고에 대해 등록했으며, 그 경고와 함께 없어졌습니다.
주입 22와 23은 이 종류에 더는 없는 걸음 비율 규칙에 대해 등록했으며, 그 규칙과 함께 없어졌습니다.
주입 4와 5는 입력을 바꾸지 저장 흐름률의 수지를 바꾸지 않으므로 K4는 그대로 성립하며, K1이 둘 다 잡습니다.

## 한계

- 엔진은 `box_mesh`와 사상 팔분체 메시에서만 검증되었습니다([엔진의 한계](../galerkin/phase_change3d.md#한계)).
  K3 (f)가 비구조 `build_mesh3d` 메시에서 이 종류의 유일한 검사입니다.
- 엔진 자신의 기준에는 엔진이 **등록, 미충족**으로 기록한 항목이 있으며(그중 G1과 주입 (d),
  [엔진의 기준](../galerkin/phase_change3d.md#기준) 참조), [무거운 단계](../galerkin/phase_change3d.md#무거운-단계)(절점 36,000개에서 1,000,000개의 메시)는
  엔진의 것이며, 이 종류의 시험은 그것을 다시 돌리지 않습니다.
- **등록, 미충족: K10 (a)의 개수.** 엔진의 경우 W6은 자기 `box_mesh`에서 위쪽으로 한 번 경고합니다. extrude 경로의
  문서로 다시 만들면 엔진은 이 종류의 메시에서 두 번 경고합니다: 위쪽(주위 온도보다 28.48 K 위, convection을 밝힘)과
  아래쪽(시간 인덱스 5에서 시작 온도보다 5.9e-3 K 아래), 그리고 `obtuse`도 밝힙니다. 이 종류는 등록대로 둘 다
  넘기며, 기대한 개수만 다릅니다.
- 값 한도는 열유속을 셉니다: 시각 151개에서 메시는 시각마다 값(절점 + 3 × 사면체) 132,000개쯤까지만 가질 수 있어,
  K3의 n = 128 막대는 거부됩니다.
- 경계면의 절점마다 온도 하나; 상수 열유속·대류·복사·열원; 몸 전체에 열원 하나; 녹은 부분의 자연 대류, 밀도 변화,
  과냉각 없음; Studio 화면 없음.
