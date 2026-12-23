# 직사각형의 상변화(`thermal.phase_change2d`)

[English](../../../../../packages/simcase/thermal_phase_change2d.md)

**한눈에**

- **하는 일:** [galerkin의 엔탈피법 상변화](../galerkin/phase_change.md)를 문서로 돌립니다. 직사각형 하나에서 재료 하나가
  녹거나 업니다: 고체·액체 열전도율과 열용량, 체적 잠열, 녹는점 또는 혼합 범위. 결과는 온도, 액체 비율, 엔탈피,
  저장 열의 잠열·현열 부분, 녹은 면적, 걸음마다의 열 수지입니다.
- **headless:** Python과 CLI. Studio는 *Studio unsupported: thermal.phase_change2d is headless Python/CLI only*로
  거부합니다.
- **한계:** 재료 하나, 평면 2D, 상수 열유속·대류·열원, 복사 없음. 엔진의 등록, 미충족 항목이 그대로 적용됩니다(아래
  [경계 위치 오차](#경계-위치-오차-메시와-시간-걸음)).

```json
{"openphysics": "0.3", "name": "neumann_strip",
 "geometry": {"length_unit": "m", "depth": null, "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 0.01}},
 "materials": {"pcm": {"source": "the two-phase Neumann problem's nondimensional values (not a material)",
   "phase_change": {
     "solid":  {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1.5 J/(m^3 K)"},
     "liquid": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "1 J/(m^3 K)"},
     "volumetric_latent_heat": "10 J/m^3", "melting_temperature": "273.15 K"}}},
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
| `geometry` | 균질 직사각형 하나: 평면 블록, 또는 재료와 feature가 없는 버전 1 `2d` 구성 요소. 배경 재료나 feature가 있으면 거부합니다: *thermal.phase_change2d takes one material on a homogeneous rectangle, named by physics.<n>.material; region documents with several materials need an engine with region tables*. 축대칭 구성 요소도 거부합니다. |
| `mesh.subdivision_count` | `[nx, ny]`, 엔진이 검증된 구조 격자 `galerkin.rectangle_mesh`(1D 문제는 `ny = 1`인 띠) |
| `materials.<m>.phase_change` | `solid`와 `liquid`(각각 `thermal_conductivity`, `volumetric_heat_capacity`), `volumetric_latent_heat`(≥ 0), 그리고 `melting_temperature`(등온) 또는 `solidus_temperature`와 `liquidus_temperature`(solidus < liquidus) 중 하나. 이 종류만 읽습니다. |
| `materials.<m>.source` | 필수: physmat에 상변화 기록이 없으므로 작성자가 값과 출처를 줍니다. `physmat:` 이름은 거부합니다. |
| `physics.<n>.material` | 로컬 재료. 재료가 여럿인 나중 판은 `thermal.transient2d`처럼 이 직사각형 형식과 나란히 `background.material`과 feature 재료를 쓰는 버전 1 영역 형식을 받으며, 이 키는 거기로 넘어가지 않습니다. |
| `physics.<n>.initial_temperature` | 균일 |
| `physics.<n>.prescribed_temperature` | 변마다 상수, 또는 연구 시각마다 값 하나(`{"unit": "K", "values": [...]}`) |
| `physics.<n>.inward_heat_flux`, `convection` | 변마다 상수(`convection`: `heat_transfer_coefficient`, `ambient_temperature`) |
| `physics.<n>.heat_source_density` | 상수 |
| `physics.<n>.mass` | `"lumped"`(기본) 또는 `"consistent"`. consistent 질량은 날카로운 경계에서 진동합니다. |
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

## 한계

- 직사각형 하나에 재료 하나. 일반 고체(용기, 핀) 옆의 상변화 물질에는 여러 영역이 필요합니다. galerkin은 이제 그것을
  풀지만(`solve_phase_change_heat_regions`), 이 종류는 아직 영역을 받지 않습니다.
- 평면만. 열유속·대류·열원은 상수이고, 고정 온도는 연구 시각마다 표본으로 줄 수 있습니다.
- 복사, 밀도 변화, 녹은 액체의 흐름, 과냉각, 부분적으로 녹은 초기 상태가 없습니다.
- 경계 위치 오차는 h에 대해 단조롭지 않습니다(위). consistent 질량은 날카로운 경계에서 진동합니다.
- 걸음은 요청한 대로이며 적응 걸음은 없습니다.
