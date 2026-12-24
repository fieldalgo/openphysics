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
- **한계:** P1만; 상수 열유속·대류·복사·열원; 엔진은 `box_mesh`와 사상 팔분체 메시에서만 검증되었고, 무거운 단계는
  아직 돌리지 않았습니다([한계](#한계)).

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
k1.json`).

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
| `physics.<n>.prescribed_temperature` | `{경계: 값}`: 상수, 또는 study 시각마다 값 하나(`{"unit": "K", "values": [...]}`). 엔진은 study 시각에서만 묻고, 다른 시각에는 이 종류의 콜백이 예외를 냅니다. |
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
  (`thermal.transient3d`의 말로); 잠열이나 혼합 범위가 있는데 `mass: "consistent"`(`physics.<n>.mass`에서); 등온
  녹는점과 같은 고정값(그 경계에서); 모르는 영역을 들거나 영역을 빠뜨린 영역별 `initial_temperature`; 시각 200개
  초과. 음수 `volumetric_latent_heat`, [0, 1] 밖의 `emissivity`, 0 K 이하의 주위·초기 온도는 읽기의 양 범위가 먼저
  `E-DOMAIN`으로 거부합니다.
- 메시 생성 후, 풀이 전(`E-CONTRACT`): 면을 하나도 고르지 않는 경계 이름; 시각 × (절점 + 3 × 사면체)로 센 저장 값이
  20,000,000개 초과(온도 이력과 열유속); 복사하는 절점의 0 K 이하 온도. 엔진의 그 밖의 `ValueError`(내부 절점 고정,
  k(T) 표를 벗어나는 온도)는 엔진의 문장을 그대로 담아 `physics.<n>`에서 `E-CONTRACT`입니다.
- 풀이 중: 수렴하지 않은 걸음(`PhaseChange3DConvergenceError`)은 `study.time`에서 `E-SOLVE`이며, 시간 인덱스, 시각,
  엔진의 이유를 알립니다.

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
- summary는 영역 표(재료, `phase_change` 또는 `inert`, 부피, 마지막 시각의 잠열·현열·녹은 부피), 걸음마다의 합,
  열 수지 식과 잠열·녹음의 정의를 말로, 그리고 조건이 없는 경계 `insulated`를 줍니다.

**경고와 알림.**

- `W-PHASE-STEP`, 2D 종류와 같이: 한 걸음 안에서 녹는 영역 절점의 `PHASE_STEP_SHARE` = 0.05보다 많이 완전 고체에서
  완전 액체로(또는 그 반대로) 바뀔 때. 정확히 0.05이면 경고하지 않습니다.
- `W-PHASE-INEXACT`: 어떤 걸음이 부정확한 Newton 방향을 썼을 때(엔진의 `DIRECT_FALLBACK_NODES` 자유 절점보다 큰
  문제에서 받아들여지지 않은 반복 풀이). 개수와 걸음을 알립니다.
- 단열 경계마다 `I-DEFAULT-BOUNDARY`, 걸음 크기가 여럿이면 `I-STEP-SIZES`, `thermal.transient3d`와 같이.

## 검증

기준은 이 종류의 코드보다 먼저, 수정 하나와 함께 2026-12-24에 등록했습니다. 테스트는
`tests/simcase/test_phase_change3d_kind.py`. Linux, Python 3.12, 한 스레드, OpenBLAS SkylakeX와 Haswell: 두 커널
모두에서 충족해야 충족입니다. 두 커널의 판정은 같고, 잰 값이 다르면 둘 다 적습니다(SkylakeX 먼저).

| 기준 | 경우 | 문턱 | 잰 값 | 판정 |
|---|---|---|---|---|
| K1 일치 | 위 문서, 그리고 같은 블록과 심을 둘 다 녹지 않게 하고 `mass: "consistent"`로 한 것을, 같은 절점과 사면체 위에서 평면으로 찾은 면으로 부른 `solve_phase_change_heat_3d`와 | 모든 배열이 비트까지 같음 | 두 실행 모두 배열 24개가 같음 | 충족 |
| K2 (a), (b), (c) | 단열된 10 mm 상자, extrude 경로, 절점 39개, Q = 1e5 W/m³, 290 K에서 액체까지 40걸음; 등온과 1 K 범위 | 얻은 저장 열 ≤ V Q t의 1e-11; 시작 ≤ 1e-12; 평균 T가 역 그래프에서 1e-9 K 안 | 1.0e-15; 5.3e-16; 0과 1.7e-13 K | 충족 |
| K2 잠열 + 현열 | K2와 같음 | = 저장 열, 상대 ≤ 1e-12 | 0 | 충족 |
| K2 액체 비율, 1 K 범위 | K2와 같음 | 평균 f가 f(H̄)에서 1e-9 안 | 0 | 충족 |
| K2 액체 비율, 등온 | K2와 같음 | 평균 f가 f(H̄)에서 1e-9 안 | H̄ = L 정확히인 t = 1200 s에서 0.179와 0.333 | **등록, 미충족**([한계](#한계) 참조) |
| K3 (a) | 두 상 Neumann 막대 0.1 × 0.005 × 0.005 m, extrude 경로, n = 64(절점 1,625개, 사면체 6,144개), 시각 151개; brentq로 λ = 0.446973; 반무한 비율 3.4e-10 | 275, 488.9, 763.9, 1100 s에서 e_s ≤ 3e-2 | 1.27e-2 | 충족 |
| K3 (b) | (a)와 같이, n = 128 | e_s ≤ 1.5e-2 | 풀이 전에 거부: 151 × (10,449 + 3 × 49,152) = 23,843,655개 저장 값, 한도 20,000,000 초과 | **등록, 미충족**: 돌릴 수 없음 |
| K3 (c) | (b)와 같음 | 1100 s의 온도 L2 ≤ (T_w − T_m)의 1e-2 | (b)처럼 거부 | **등록, 미충족**: 돌릴 수 없음 |
| K3 (e) | (a)와 (b) | e_s(128) < e_s(64) | (b)처럼 거부 | **등록, 미충족**: 돌릴 수 없음 |
| K3 (f) | 같은 막대를 `build_mesh3d` 경로의 상자로, 1.5625 mm(절점 1,862개, 사면체 5,924개) | e_s ≤ 3e-2 | 1.02e-2 | 충족 |
| K4 (i), (ii), 누적 | K1, K2(둘 다), K3 (a), 저장된 흐름률에서 | 걸음마다 (i) ≤ 1e-12, (ii) ≤ `heat_rate_magnitude`의 1e-10; 누적 ≤ 1e-10 | 많아야 2.5e-17; 2.3e-13; 6.3e-14 | 충족 |
| K5 영역 | K1 | 녹지 않는 영역의 잠열과 녹은 부피 0, 녹지 않는 사면체에만 닿는 절점에서 f = 0; Σ_r(잠열 + 현열) = 저장 열과 영역 부피 ≤ 1e-12 | 0, 0, 0; 9.9e-17과 2.0e-16; 0 | 충족 |
| K6 저장 파일 | `python -m simcase run`으로 돌린 K1 | 파일 넷; `fields.npz` = 결과, 비트까지; 모든 배열이 레지스트리 양이거나 구조 | 충족 | 충족 |
| K7 거부 | "거부"의 항목마다; 엔진의 내부 절점·표 거부; 반복 한 번 상한 | 경로와 코드; 항목에서 `E-CONTRACT`; 시간 인덱스가 있는 `E-SOLVE` | 충족(코드는 위에 적은 대로) | 충족 |
| K8 경고 | 한 걸음에 다 녹음; K3 (a); 100개 중 4, 5, 6개 절점이 바뀜; 강제한 부정확 방향; K1의 단열 면 | 거기서 `W-PHASE-STEP`, K3 (a)에서는 없음, 비율 > 0.05; 강제할 때만 `W-PHASE-INEXACT`; y1과 z0에 `I-DEFAULT-BOUNDARY` | 충족 | 충족 |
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
| 9 | `W-PHASE-STEP` 비율 0.5 | K8 | K8 |
| 10 | `mass: "consistent"`를 lumped로 넘김 | K1(consistent 실행) | K1(consistent 실행) |
| 11 | 절점 필드에서 시각 0을 버림 | K6, K2 | K6, K2, K1 |
| 12 | 영역별 초기 온도를 다른 영역에 줌 | K1 | K1, K4, K5, K6 |
| 13 | 수렴 오류를 그냥 `ValueError`로 잡음 | K7 | K7 |
| 14 | 시각·값 한도를 하나 틀리게 | K7 | K7 |
| 15 | `W-PHASE-INEXACT`를 내지 않음 | K8 | K8 |
| 16 | 값 개수에서 `heat_flux`를 뺌 | K7 | K7 |

주입 4와 5는 입력을 바꾸지 저장 흐름률의 수지를 바꾸지 않으므로 K4는 그대로 성립하며, K1이 둘 다 잡습니다.

## 한계

- 엔진은 `box_mesh`와 사상 팔분체 메시에서만 검증되었습니다([엔진의 한계](../galerkin/phase_change3d.md#한계)).
  K3 (f)가 비구조 `build_mesh3d` 메시에서 이 종류의 유일한 검사입니다.
- 엔진 자신의 기준에는 엔진이 **등록, 미충족**으로 기록한 항목이 있으며(그중 G1과 주입 (d),
  [엔진의 기준](../galerkin/phase_change3d.md#기준) 참조), 무거운 단계(절점 74,000개에서 1,000,000개의 메시)는
  [아직 돌리지 않았습니다](../galerkin/phase_change3d.md#아직-돌리지-않은-것).
- **등록, 미충족: 등온 상자에서 K2의 액체 비율.** t = 1200 s에서 평균 엔탈피가 정확히 잠열입니다. 몇몇 절점
  (SkylakeX에서 39개 중 7개, Haswell에서 13개)이 그 걸음을 평탄부보다 1.5e-8 J/m³ 위에서 끝내고, 온도가 녹는점으로
  반올림되며, 엔진은 그 액체 비율을 1이 아니라 0으로 알립니다. 그래서 평균이 0.179와 0.333만큼 어긋납니다. 엔탈피,
  온도, 저장 열은 맞고(K2 (a)–(c) 충족), 다른 모든 시각도 맞습니다.
- 값 한도는 열유속을 셉니다: 시각 151개에서 메시는 시각마다 값(절점 + 3 × 사면체) 132,000개쯤까지만 가질 수 있어,
  K3의 n = 128 막대는 거부됩니다.
- 경계면의 절점마다 온도 하나; 상수 열유속·대류·복사·열원; 몸 전체에 열원 하나; 녹은 부분의 자연 대류, 밀도 변화,
  과냉각 없음; Studio 화면 없음.
