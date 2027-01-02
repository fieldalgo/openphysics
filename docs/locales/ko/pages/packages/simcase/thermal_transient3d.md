# 3D 구성 요소의 과도 열(`thermal.transient3d`)

[English](../../../../../packages/simcase/thermal_transient3d.md) | **한국어**

[문서 홈](../../index.md)

처음이라면 [따라 하는 안내](thermal_transient3d_tutorial.md)부터 보세요.

`thermal.transient3d`는 형식 0.3 문서에서 버전 1 형상 블록([형상 문서](geometry_document.md))의 `3d` 구성 요소
하나에 대해 과도 열전도 C ∂T/∂t − ∇·(k∇T) = Q를 풉니다. 구성 요소는
[`thermal.steady3d`](thermal_steady3d.md)의 경로로 메시하고, 경계 이름은 같은 선택자 규칙으로 해석합니다. 그다음
`galerkin.transient_heat3d.solve_transient_heat_3d`([3D 과도 열전도](../galerkin/transient_heat3d.md))로 풉니다.
이 솔버는 P1 사면체, 일관 열용량, 후진 오일러를 씁니다. Studio의 [3D 보기](studio_3d.md)도 실행합니다.

```json
{
  "openphysics": "0.3",
  "name": "Heater pulse in a bar",
  "materials": {"bar": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1000 J/(m^3 K)"}},
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "m",
    "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05, "zmin": 0, "zmax": 0.2},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "rod", "thickness": 0.2, "material": "bar"}]}]}}},
  "physics": {"heat": {
    "type": "thermal.transient3d",
    "initial_temperature": "300 K",
    "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
    "heat_source_density": "1000 W/m^3",
    "heat_source_window": ["1 s", "3 s"]}},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.5, 1, 2, 3, 4, 5, 7]}},
  "mesh": {"element_size": "0.025 m"}
}
```

```python
from simcase import Document, run
result = run(Document.load("bar3d.json"))
result.time, result.temperature, result.stored_heat   # (S,) s, (S, N) K, (S,) J
result.save("out/")                                   # summary.json, fields.npz, model.json, log.txt
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.thermal_conductivity` | 메시된 모든 영역의 재료에 필수, W/(m K): 값 하나, [재료 축을 따른 값 셋](thermal_steady3d.md#재료-축을-따른-열전도율)(`radiation`이나 표와 함께 쓸 수 없음) 또는 [온도 표](thermal_conductivity_table.md)(k(T), 구간마다 Newton) |
| `materials.<m>.volumetric_heat_capacity` | 메시된 모든 영역의 재료에 필수, J/(m³ K) |
| `physics.<name>.material_axes` | 열전도율이 값 셋인 영역의 [축](thermal_steady3d.md#재료-축을-따른-열전도율). 없으면 전체 좌표축 |
| `physics.<name>.initial_temperature` | 필수. 모든 절점에 같은 온도 하나, 예: `"300 K"` |
| `physics.<name>.prescribed_temperature` | `{경계 이름: 온도}`. 시간에 따라 바뀌지 않으며 `initial_temperature`와 같아야 합니다. 기본값 `{}` |
| `physics.<name>.heat_source_density` | W/m³. 키는 [thermal.steady3d](thermal_steady3d.md#키)와 같습니다 |
| `physics.<name>.heat_source_window` | `["t_on", "t_off"]`, 예: `["1 s", "3 s"]`, t_on < t_off. 두 끝은 모두 study 시각이어야 합니다. 창 안의 구간에서만 열원이 켜집니다. 없으면 항상 켜져 있습니다 |
| `physics.<name>.accept` | `{코드: 까닭}`: 실행의 `W-TIME-STEP`, `W-TRANSIENT-OVERSHOOT`, `W-CONTACT-WITHOUT-AREA` 경고를 확인한 것으로 보아 `run --strict`가 통과함 |
| `physics.<name>.inward_heat_flux` | `{경계 이름: 열유속}`, W/m², 물체로 들어가면 양수, 상수 |
| `physics.<name>.convection` | `{경계 이름: {"heat_transfer_coefficient": h, "ambient_temperature": T_a}}`, h ≥ 0, 상수 |
| `physics.<name>.radiation` | `{경계 이름: {"emissivity": ε, "ambient_temperature": T_∞}}`, ε는 [0, 1]의 단위 없는 수, T_∞ > 0 K, 상수. 면이 면적당 ε σ (T⁴ − T_∞⁴)를 잃습니다([복사](#복사)) |
| `physics.<name>.check_resolution` | `true`(기본) 또는 `false`: [마지막 시각의 메시 검사](#마지막-시각의-메시-검사)를 할지; `false`는 `I-HEAT-RESOLUTION-SKIPPED` 한 줄을 남깁니다 |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`. 음이 아닌 시각을 2개 이상 200개 이하로, 엄격히 증가하게 적습니다([2D 형식](thermal_transient2d.md)) |
| `mesh.element_size` | 필수. [`thermal.steady3d`](thermal_steady3d.md#키)의 다른 메시 키도 받습니다 |

네 조건 맵의 경계 이름은 [`thermal.steady3d`](thermal_steady3d.md#키)의 규칙을 따릅니다.

- extrude 경로에서는 `z0`, `z1`, `left`, `right`, `bottom`, `top` 가운데 하나입니다.
- meshloom 경로에서는 태그, 이름 붙은 경계 선택, 출처 이름, 특징 id 가운데 하나입니다.
- builder 경로에서는 태그, 바깥 부분, 특징 id 가운데 하나입니다.

열유속이나 대류의 이름이 정확히 그 면들의 메시 태그가 아니면 `joule.steady3d`처럼 태그를 다시 붙인 메시
사본에서 풉니다. 그 면들은 원래 태그에서 그 이름으로 옮겨 가고, 다른 면은 모두 자기 태그를 유지합니다.
그래서 `domain.z1`이나 그것의 선택은 같은 문서를 `z1`로 쓴 것과 비트 단위로 같은 이력을 줍니다. 두 맵에 모두
있는 이름은 태그와 마찬가지로 같은 면에 열유속과 대류를 더합니다.

고정 온도도 대류도 없는 따로 떨어진 몸체는 거절하지 않고 풉니다(정상 종류는 거절합니다). 열용량이 초기 온도에서
그 온도를 정하고, 그 몸체의 열원만 그것을 데웁니다. `tests/simcase/test_thermal3d_separate_bodies.py`가 붙든
몸체에서 0.5 mm 떨어진 몸체를 정확한 균일 상승 T0 + q t / C와 h = 0.5, 0.25 mm에서 상승의 1e-10까지(2026-12-07
측정 0), 저장 열을 q V t와 비교합니다.

조건이 없는 바깥 면은 모두 단열입니다. 이름이 주어지지 않은 기본 태그는 한 번씩 `I-DEFAULT-BOUNDARY`로
알립니다. 열원은 galerkin처럼 각 구간을 그 중점에서 봅니다. 창의 두 끝이 study 시각이므로 일부만 켜지는 구간은
없습니다. study 시각의 서로 다른 시간 간격이 둘 이상이면 읽기 단계가 `study.time`에 `I-STEP-SIZES`를 한 번 알립니다:
`<n> distinct step sizes (sizes that differ only by rounding count as one); the solve builds up to
<m> factorizations and keeps at most <h> at a time`. 세 수는 study 시각에 대한
`galerkin.transient_heat3d.transient_heat_3d_factorization_plan`의 값으로, galerkin의
[3차원 과도 열](../galerkin/transient_heat3d.md) 풀이가 쓰는 묶음 규칙을 따릅니다. 그래서 float64 차이가 네 값인
`linspace(0, 1, 11)`은 간격 하나이고 알리지 않습니다. 메시가 생기기 전에는 자유 절점이 있는지 알 수 없으므로
"up to"라고 적으며, 모든 절점이 고정된 실행은 분해하지 않습니다. 이 수는 열 풀이의 것이며, 구간 안에서 반복 풀이를
하는 종류는 이 수를 인용하지 않습니다.
메시 진단은 [`thermal.steady3d`](thermal_steady3d.md#키)와 같습니다. `build_mesh3d` 결과의 `I-MESH-ESTIMATE`와
`I-SURFACE-SAMPLED`, 그리고 meshloom과 extrude 경로의 `I-THIN-LAYER`입니다.

코드와 경로를 붙여 거부하는 경우:

| 경우 | 코드, 경로 | 메시지 |
|---|---|---|
| 초기 온도와 다른 고정 온도 | `E-CONTRACT`, `physics.<n>.prescribed_temperature.<name>` | `Initial temperature 300 K differs from Fixed temperature 301 K on z1; at t = 0 they must agree.` |
| study 시각이 아닌 창 끝 | `E-CONTRACT`, `physics.<n>.heat_source_window[i]` | `Source window end 0.3 s is not a study time; add it to study.time.` |
| `volumetric_heat_capacity`(또는 `thermal_conductivity`)가 없는 재료 | `E-PROPERTY-MISSING`, `materials.<m>.volumetric_heat_capacity` | `Volumetric heat capacity is missing for <m>; thermal.transient3d needs it.`(영역 이름이 재료 이름과 다르면 재료 뒤에 영역: `for Cu (region via)`) |
| 증가하지 않는 시각 | `E-CONTRACT`, `study.time.values[i]` | `study.time step[i]: expected increasing times` |
| 시각 200개 초과 | `E-CONTRACT`, `study.time` | `study.time: 201 times; thermal.transient3d takes at most 200` |
| 온도 값(시각 수 × 절점 수) 20,000,000개 초과. 메시한 뒤, 풀기 전에 검사합니다 | `E-MESH-ESTIMATE`, `study.time` | `200 times × 105,633 nodes = 21,126,600 temperature values; the limit is 20,000,000. Use fewer study times or a larger mesh.element_size.` |
| 유한하지 않은 풀이 온도. 푼 뒤에 검사합니다 | `E-CONTRACT`, `physics.<n>` | `physics.heat: the solved temperature is not finite at t = … s, at (…) m; use shorter intervals between study times or check the inputs.` |
| 0 K 이하의 풀이 온도. 푼 뒤에 검사합니다 | `E-TEMPERATURE-NONPOSITIVE`, `physics.<n>` | `the solved temperature falls to -4733.27 K at t = 1000 s, at (…) m; check the heat leaving the body; with no heat sink, use shorter intervals between study times.` |
| 에너지 불균형이 온도 수준을 실행의 가장 높은 온도의 1e-6보다 많이 옮기는 구간. 푼 뒤에 검사합니다 | `E-CONTRACT`, `study.time` | `study.time: on the interval from 0 s to 1e+12 s the energy balance leaves an error of the temperature level of … K, more than the limit of … K (1e-06 of the largest temperature); the solve cannot keep its digits on this interval. Use shorter intervals between study times, or check the material values (thermal conductivity, heat capacity).` |

다음도 거부합니다.

- 안쪽 면의 고정 온도, 열유속, 대류(`Fixed temperature needs an outer face; <name> is inside.`, 나머지 둘은
  `Heat flux` 또는 `Convection`).
- 고정 온도도 있는 이름의 열유속 또는 대류.
- 메시를 만든 뒤 그 이름의 경로에서 `E-CONTRACT`로 거부: 다른 이름의 고정 온도가 가진 면의 열유속이나
  대류(`<path>: domain.z1 names faces that z1 holds at a fixed temperature; a heat flux cannot act on a
  fully prescribed-temperature face`), 면을 공유하는 두 열유속·대류 이름(`domain.z1 and z1 share faces;
  give each outer face one heat flux or convection key.`, 뒤의 이름에서).
  고정 온도가 가진 면의 거부는 그 면 하나를 가진 고정 온도 이름 가운데 문서 순서로 첫 번째를 댑니다.
  면 공유 거부는 그보다 먼저 읽힌 이름 가운데 첫 번째를 댑니다. 열유속 이름을 문서 순서로 읽은 다음 대류 이름을 읽으므로, 대류를 먼저 적은 문서도 열유속 이름을 받습니다.
- 면을 하나도 고르지 않는 이름(`E-SELECTION-UNKNOWN`).
- 알 수 없는 열원 키, 영역이면서 다른 피처의 id인 키, 영역의 일부만 고르는 키(`'<key>' selects part of region '<r>' (feature '<key>' shares it with '<other>'); a heat source key names whole regions`), 메시된 셀을 하나도 고르지 않는 키, 다른 키가 이미 고른 영역을 고르는 키(`E-SELECTION-UNKNOWN`, 그 키에서). 영역 키와 경계 키는 같은 방식으로 알립니다. 이름에 대한 엔진의 거부는 그 말을 그대로 두고 그 키에서 `E-SELECTION-UNKNOWN`으로 냅니다. meshloom 경로가 아니면 이름 붙인 선택을 키로 쓸 때 경로 이름을 밝혀 거부합니다.
- physics 항목의 `thermal_conductivity`나 `volumetric_heat_capacity`. 둘 다 `materials`에서 옵니다.
- 객체로 적은 초기 온도. 균일한 값만 받습니다.
- `2d` 또는 축대칭 구성 요소, 구성 요소 여러 개.
- 문서의 값을 쓸 수 없는 풀이, `physics.<n>`에서: `E-CONTRACT`(`physics.<n>: the thermal.transient3d solve
  cannot use these inputs (<galerkin's sentence>).`). galerkin의 `transient heat solve failed the free residual
  tolerance on interval <i>`도 여기에 듭니다. 전에는 `E-DOMAIN`이었지만, 이제 galerkin이 그 검사의 척도에 가장 작은
  정규 double의 하한을 두어 시험이 찾을 수 있는 어떤 입력도 거기에 이르지 않습니다(이르던 1e-300 W/m³ 열원은 이제
  풀립니다).
  이웃한 고정 면 때문에 모든 면의 세 노드가 고정된 열유속·대류 이름(한 칸 길이 막대의 옆면)은 풀이가 이렇게
  거부합니다(`E-CONTRACT`). 그런 면이 일부뿐인 이름(두 고정 면이 만나는 모서리 삼각형)은 풀며, 그 면들은
  반력에 들어갑니다.
- `results.plots`.

크기 한도는 이력을 묶어 둡니다. 문서가 무엇을 저장하든 galerkin은 온도 (S, N)과 절점 열률 이력 여섯 개
(S − 1, N)을 모두 float64로 돌려줍니다. 따라서 온도 값 2e7개는 이력 약 7 × 8 B × 2e7 = 1.12 GB, 온도 값 하나에 56 B에 해당합니다.
Linux x86-64(Python 3.12.3, 2026-12-01)에서 실행마다 새 프로세스로, 실행 뒤의 최대 RSS에서 실행 전 값을
빼서 히터 막대(h = 0.004 m, 절점 14,739개, 1/16 s 간격, 열원 창 없음)에서 본 값은 S = 2, 51, 101, 200에서
157.3, 166.4, 205.0, 295.8 MiB입니다(두 번째: 155.5, 166.9, 205.4, 296.1 MiB). 네 점의 최소 제곱 기울기는
온도 값 하나에 52 B(두 번째 52.6 B), S = 101에서 200 사이는 65 B입니다. 관찰값이지 한도가 아닙니다. 희소 분해는 그 위에 더해지며, 시각 한도가 아니라
모든 메시 경로에서 `mesh.element_count_limit`만이 묶습니다.

## 마지막 시각의 메시 검사

실행이 끝나면 **마지막 단계**의 열을 같은 메시에서 2차 요소로 다시 풀고, [`thermal.steady3d`](thermal_steady3d.md#메시-검사)의
`W-HEAT-RESOLUTION`이 같은 한계와 문장으로 둘을 견줍니다. 견주는 것은 구성 요소 전체와 영역마다 가장 높고 낮은 온도입니다.
실행은 후진 오일러이므로 마지막 단계는 M (T_N − T_{N−1}) / Δt + K T_N = f_N을 풉니다. 검사는 2차 요소로 K₂ T = f_N + s를
푸는데, s = −ρc (T_N − T_{N−1}) / Δt는 실행이 그 단계 동안 저장한 열이며 실행에서처럼 사면체 안에서 선형입니다. 초기 온도도
주어진 온도에 들어가므로, 아직 데워지는 부품은 그 상승에 견주어 판정됩니다. 문장은 "at the last time only (t = … s; earlier
times are not checked)"로 시작합니다. 결과는 비트까지 그대로입니다.

- 메시를 판정하며 시간 간격은 판정하지 않습니다. s는 실행 자신의 이산 변화율이고, 간격은 W-TIME-STEP이 말합니다. 마지막 단계
  전에 쌓인 메시 오차는 s 안에 있어 보이지 않습니다. 변화율이 거친 실행 자신에서 오므로 검사는 마지막 상태의 오차 전부보다
  적게 봅니다. 놓치는 쪽은 침묵 쪽입니다. 간격이 크면 s가 작고, 검사는 마지막 상태의 정상 검사가 됩니다.
- 이 종류에는 `W-SOURCE-RESOLUTION`을 하지 않습니다. 사면체마다나 꼭짓점마다 주는 열원을 읽지 못하기 때문입니다.
- 전도도 표, 복사, 재료 축을 따른 전도도, `check_resolution: false`, 다중물리 결합이 넣는 열원에는 하지 않고
  `I-HEAT-RESOLUTION-SKIPPED`가 까닭을 말합니다. 사면체가 90,000개를 넘으면 `W-CHECK-FAILED`를 남깁니다. 같은 열을 푸는
  `mechanics.transient_thermoelastic3d`는 이 검사를 하지 않습니다.
- 무작위 문서 160건(핀 달린 판, 판 위 칩, 층 쌓기; 시드 140, 2027-01-02)을 같은 시각으로 두 번과 네 번 세분한 메시의 같은
  문서에 마지막 시각에서 견주어 판정했습니다. 판정 표본의 틀린 실행(5 % 넘게 틀림) 57건 중 침묵한 것은 0건이고, 그중 20건은 아직 데워지는
  중이었습니다. 판정 뒤 독립 검토의 문서 45건에서는 틀린 18건 중 2건이 침묵했습니다: 6.4 % 높은 핀 달린 판과 5.1 % 틀린 칩. 마지막 단계에 열원을 끈 문서에서 5 % 넘게 틀린 20건 중 침묵한 것도 없습니다. 200건 모두 결과 배열의 비트가 같았습니다.
- 맞다고 판정된 실행의 경고는 등록했으나 미충족입니다: 38건 중 1건.
- 1 % 안으로 판정된 실행의 경고는 등록했으나 미충족입니다: 30건 중 1건.
- 그 실행은 0.06 mm 층을 데운 얇은 층 쌓기입니다. 닫힌 꼴은 한 경계면을 실행보다 상승의 6.5 % 낮게 두고, 검사의 2차 풀이가
  그 값을 줍니다. 두 번과 네 번 세분한 메시도 얇은 층마다 요소가 하나뿐이라 같이 틀렸습니다(판정 뒤에 찾음).
- 비용은 들어갈 코드로 판정하며, 검토에서 마지막 단계 풀이가 모든 크기에서 인수분해됨을 찾은 뒤 따로 쟀습니다. 사면체가 많아야
  3,000개쯤인 그 표본에서 실행의 중앙값 15 %, 메모리는 많아야 112 MB였습니다. 인수분해하던 풀이로 잰 첫 측정은 중앙값 15 %,
  최대 1.82배였습니다.
- 실행의 1.5배라는 시간 한계는 등록했으나 미충족입니다: 실행이 0.09 s인 층 쌓기에서 1.57배.
- 메시가 크고 단계가 적으면 검사가 실행의 다섯 배쯤 걸릴 수 있습니다. 사면체 50,076개와 67,368개에 4단계인 층 쌓기에서 실행
  1.07 s와 1.45 s 곁에 4.6 s와 6.7 s가 들었고, 최대 메모리는 204 MB와 231 MB에 견주어 402 MB와 492 MB였습니다. 기본 시험에는
  많아야 31 s를 더합니다.

## 복사

`radiation`은 [`thermal.steady3d`](thermal_steady3d.md#키)와 같은 꼴(상수만)이며 galerkin의
[과도 3D 복사](../galerkin/thermal_radiation.md#과도-3d)에 그대로 넘깁니다. 후진 Euler 구간마다 이전
상태에서 정확한 접선의 Newton 방법으로 풉니다.

```json
"radiation": {"z1": {"emissivity": 0.8, "ambient_temperature": "250 K"},
              "left": {"emissivity": 0.4, "ambient_temperature": "320 K"}}
```

- 복사 이름은 대류 이름과 같은 선택 규칙과 거부를 따르고, 같은 방식으로 태그를 다시 붙입니다. 한 이름이
  `convection`과 `radiation`에 모두 있으면 같은 면에서 둘 다 작용합니다.
- 빈 객체는 키가 없는 것과 같습니다. 복사하는 면이 없고 결과 형식도 그대로입니다.
- 비어 있지 않은 `radiation`이 있으면 결과는 `thermal.transient3d-result-v3`입니다. v2에 다음이 더해집니다:
  되풀이한 `radiation` 입력, 구간별 `outward_radiative_heat_rate`(요약 합계와 (S − 1, N) 필드),
  `outward_heat_rate`·`heat_rate_imbalance`·총열률 D·`balance_equation`의 복사 항,
  `outward_heat_rate_by_boundary`의 복사 이름별 값(구간 끝에서 ε σ (∫T⁴ dA − T_∞⁴ A), 면의 선형 보간을 정확히 적분).
- Newton 풀이가 수렴하지 않는 구간은 `physics.<n>`에서 `E-DOMAIN`으로 거부하며, galerkin의 사유와 반복 수를 적습니다.
- 방사율과 주변 온도는 상수입니다. galerkin의 시간 의존 주변 온도(`callback(time)`)는 문서 꼴이 없습니다.
- 이 종류가 받지 않는 것(`E-KEY-UNKNOWN`): `natural_convection`. 제공하지 않는 것: 온도 의존 열전도율과
  복사를 함께 쓰는 것(galerkin이 과도 3D에서 거부), 면 사이 복사(`enclosure_radiation`, 정상만),
  `thermal.transient2d`의 복사. `simcase export`는 이 배치를 받지 않습니다.

코드와 경로를 붙여 거부하는 것: 고정 온도 이름의 복사(`E-CONTRACT`, `… a radiation cannot act on a fully
prescribed-temperature face`), 면을 고르지 않는 이름(`E-SELECTION-UNKNOWN`), [0, 1] 밖의 방사율이나 0 K 이하의
주변 온도(`E-DOMAIN`, 그 값에서), 물리량이 아닌 주변 온도(`E-UNIT-UNKNOWN`).

측정 전에 정한 검사(`tests/simcase/test_thermal_transient3d_radiation.py`,
`tests/simcase/test_crosscheck_skfem_thermal_transient3d_radiation.py`. Linux x86-64, Python 3.12,
2026-12-15). 측정 열은 관측값이고, 각 검사의 판정은 기준값입니다.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| S1 | E1(extrude, `z1`·`left`에 복사, `z1`에 대류)과 카드 1(meshloom, `z1`·`x1`에 복사)을 `simcase.run`으로 푼 것과 `build_thermal3d_mesh` + `solve_transient_heat_3d`를 직접 부른 것 | 온도, 복사 열률, Newton 기록이 비트까지 같음 | 두 경로 모두 같음 |
| S2 | `radiation` 없는 문서 여섯(E1, 유속·대류만 있는 E1, `convection: {}`인 E1, 창이 있는 카드 1, 유속·대류·창이 있는 카드 1, Studio 실행 기록 고정 문서)을 기준 커밋과 비교 | `summary.json`(시간 측정 제외), `fields.npz`의 모든 배열, `model.json`이 바이트까지 같음 | 같음, 모두 v2 그대로 |
| S3 | 1 cm 정육면체, k = 1e6 W/(m K), ρc = 1e6 J/(m³ K), 여섯 면 모두 ε = 0.8로 300 K에, 1000 K에서 정확히 500 K까지, A/V = 6/변인 암시적 닫힌 해 t(T)와 비교, 같은 간격 25·50·100·199걸음(문서는 시각을 최대 200개 받음) | 199걸음 끝 오차 ≤ 낙차의 2e-3, 쌍마다 차수 ln(e_a/e_b)/ln(b/a) ≥ 0.9, 마지막 쌍(r = 199/100)의 1차 Richardson ≤ 2e-4 | 낙차의 1.525e-2, 7.744e-3, 3.904e-3, 1.970e-3; 차수 0.978, 0.988, 0.994; Richardson 1.7e-5 |
| S4 | 중심층 열원이 늘 켜진 E1, 1e7 s까지 등비 40걸음, 같은 경계의 `thermal.steady3d` 문서와 비교 | max \|T − T_steady\| / max T_steady ≤ 1e-8 | 3.7e-16(1.1e-13 K) |
| S5 | S1의 E1 | 모든 구간 `relative_conservation_residual` ≤ 1e-10 | 5.5e-16 |
| S6 | 두 상자(k 2와 20 W/(m K)), meshloom 경로 1 mm: `x0` 고정, `x1`·`y1` 복사, `x1` 대류, `z0` 유속, 열원, 다섯 걸음. 같은 메시에서 scikit-fem 자체 P1 꼴과 Newton 반복과 비교 | 온도와 복사 열률 이력 상대 1e-9 | 1.0e-14, 3.9e-14 |
| S7(보고만) | 4 mm 정육면체, `left` 1000 K 고정, `right`·`top`에 복사(0.9, 300 K), 20 s, h = 1, 0.5, 0.25 mm에 10, 40, 160걸음(Δt ∝ h²) | 없음 | 20 s의 저장 열 118.018, 117.783, 117.722 J(셋에서 차수 1.96); (4, 4, 2) mm의 온도 827.608, 825.698, 825.237 K(차수 2.05); 복사 에너지 21.598, 21.610, 21.606 J는 단조가 아님(차 1.1e-2 다음 −3.6e-3 J, 상대 5e-4) → 차수를 읽지 않음 |
| S8 | 위의 거부와 `natural_convection` | 코드와 값의 경로 | 적은 대로 |

등록하지 않고 코드와 함께 더한 것: `outward_heat_rate_by_boundary`의 복사 이름 값의 합이 절점 복사 열률
합계와 1e-12 안에서 같음; `radiation: {}`은 키 없는 실행과 같음.

## 이미 있는 메시에서

`simcase.solve_transient_thermal3d(doc, mesh, verbose=True)`는 `thermal.transient3d` 문서를
`simcase.build_thermal3d_mesh(document)`의 결과에서, 또는 그 메시를 `simcase.mesh3d_from_arrays`로 다시 읽은
것에서 풉니다. 결과는 `simcase.run`이 돌려주는 것과 비트까지 같고, 메시 시간은 없습니다. `run`은 메시 단계 뒤에
바로 이 풀이를 합니다. 다른 경로의 메시는 [`solve_thermal3d`](thermal_steady3d.md#이미-있는-메시에서)처럼
거부합니다(`E-CONTRACT`). 구성 요소와 다른 물체의 메시도 거부합니다([견주는 것](thermal_steady3d.md#문서와-견주는-것)).

## 결과

`summary.json`의 `result_format`은 `thermal.transient3d-result-v2`(공유 모서리를 나누기 전은 v1, 비어 있지 않은
[`radiation`](#복사)이 있으면 v3), `field_layout`은
`thermal3d-transient-p1-node-tet-regions-v1`입니다. 형식 0.3 결과의 공통 봉투, `mesh_route`, 영역(재료,
사면체, 부피), 재료, 메시 개수와 태그, 되풀이한 입력이 들어 있습니다. 이 종류의 키는 다음과 같습니다.

| 키 | 기준 | 뜻 |
|---|---|---|
| `time` | 시각 | `{"unit": "s", "values": [...]}`, study 시각 |
| `minimum_temperature`, `maximum_temperature` | 시각 | K |
| `minimum_temperature_location`, `maximum_temperature_location` | 시각 | `{"node", "position" (m), "regions"}`. 같으면 절점 번호가 가장 작은 것을 고릅니다. `regions`는 그 절점을 가진 사면체들의 영역을 정렬해 나열하므로, 경계면 위 절점은 두 영역을 모두 적습니다 |
| `stored_heat` | 시각 | J, 일관 열용량 행렬로 1ᵀ M T, 0 K에서 0 |
| `generated_heat_rate` | 구간 | W, 열원에서, 물체로 들어가면 양수 |
| `heat_storage_rate` | 구간 | W |
| `outward_heat_rate` | 구간 | 경계를 지나는 W: `outward_prescribed_heat_rate + outward_convective_heat_rate − Σ reaction` |
| `outward_heat_rate_by_boundary` | 구간 | 조건 맵의 이름마다 `{이름: W}`. 고정 이름은 그 절점의 반력에 음수를 붙인 값(모서리를 공유하는 이름들은 [3D 정상 열](thermal_steady3d.md#고정-온도-이름별-열률)과 같이 나눔), 열유속 이름은 −q A, 대류 이름은 h(∫T dA − T_a A), 복사 이름은 ε σ (∫T⁴ dA − T_∞⁴ A)(두 맵에 있는 이름은 둘을 더함) |
| `outward_reaction_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate` | 구간 | W, 합계 |
| `heat_rate_imbalance` | 구간 | W, 장부 잔차: 저장 − 생성 − 반력 + 지정 + 대류 |
| `relative_conservation_residual` | 구간 | \|imbalance\|를 실행의 가장 큰 총 열률 D로 나눈 값(아래) |
| `largest_gross_heat_rate` | — | W, D(아래) |
| `insulated` | — | 조건이 없는 바깥 이름, 정렬 |

열률은 galerkin처럼 구간 끝에서 잽니다. 한 구간의 `stored_heat` 변화는 그 길이에 `heat_storage_rate`를 곱한
값입니다.

**상대 잔차.**
- D_k는 구간의 총 열률로, 절점마다 \|저장\| + \|생성\| + \|반력\| + \|지정\| + \|대류\|를 더한 합입니다.
  경계가 아니라 절점에 대해 더하는 까닭은, 한 면 안에서 부호가 반대인 흐름이 그 경계의 합계에서 상쇄되기
  때문입니다.
- 키는 \|imbalance_k\| / D이고, D = max_k D_k는 실행의 가장 큰 총 열률로 `largest_gross_heat_rate`(W)로
  보고합니다. D가 0이면 모든 항과 불균형이 0이므로 모든 구간에서 0입니다. D가 유한하지 않으면(double의 한계에
  가까운 열률로, 어떤 문서도 닿지 않습니다) `ValueError`로 거부합니다.
- 바르게 푼 경우 불균형은 전도 항의 반올림으로, 카드 1에서는 걸음과 상관없이 약 1e-14–3e-14 W입니다. 대류만으로
  잡힌 물체는 예외입니다. galerkin이 구간 증분을 영역별로 나눈 뒤(2026-12-06) 아래의 가라앉는 실행은 1e-19–4e-16 W이고,
  가장 큰 키가 더 이상 걸음과 함께 커지지 않습니다(CI의 Linux 실행기에서 시험 격자 다섯 개에 5.1e-15, 7.2e-15,
  1.1e-13, 1.1e-14, 5.9e-12). D는
  연구 시각에 따라 달라집니다. 아래의 가라앉는 실행은 첫 걸음이 1 ms이면 D = 7.73e-2 W, 걸음이 100 s이면
  8.10e-5 W입니다.
- 카드 1에서 시험의 연구 시각으로 잰 값(Linux x86-64, Python 3.12.3, 기본 커널, 2026-12-01)은 모두 1e-9
  이하입니다.
  - `z1` 대류로 300 K에서 400 K로 가라앉는 물체, 200 s까지 시각 60개: 3.2e-13(2026-12-06부터 5.1e-15, 위).
  - `z0`에 300 K, `z1`에 400 K의 대류 주위 온도 사이에 있는 벽: 1.5e-13.
  - `z1`에 +1e3 W/m², `z0`에 −1e3 W/m² 열유속: 카드 1에서 3.1e-15, extrude 층 쌓기에서 1.1e-14.
  - 0.25–1 s에 열원이 켜진 단열 카드: 열원이 켜진 0.75–1 s에서 가장 큰 1.3e-12, 창이 지난 뒤 8.2e-13과
    7.0e-13.
  - 1 ms 펄스 뒤 20 s까지 주위 온도로 식는 물체: 펄스 구간에서 4.3e-15, 식는 동안 2.7e-15 이하.
- 실행의 가장 큰 생성률의 1 %만큼 저장 오차를 넣으면 구간에 흐름이 있든 없든 5.0e-3으로 읽힙니다.
- 쓰이지 않는 대류 항목(h = 0)은 키의 바이트를 바꾸지 않습니다.
- 풀이 자체의 검사는 모든 구간이 통과해야 하는 galerkin의 자유 잔차입니다. 이 키에는 문턱값을 적용하지
  않습니다. 보고할 뿐 검사하지 않습니다.

**실행 단위의 척도가 숨기는 것.**
- 걸음이 길거나 천천히 가열되는 실행은 바르게 풀어도 더 크게 읽힙니다. 불균형은 반올림에 머무르는데 D가
  줄기 때문입니다. 가라앉는 물체를 다섯 시각 격자에서 잰 값(같은
  기계, 같은 날):

  | 연구 시각 | D (W) | 가장 큰 키 |
  |---|---|---|
  | 200 s까지 구간 60개 | 7.73e-2 | 3.2e-13 |
  | 200 s까지 구간 2개 | 8.10e-5 | 3.5e-10 |
  | 2000 s까지 구간 2개 | 8.11e-6 | 1.4e-9 |
  | 20000 s까지 구간 2개 | 8.11e-7 | 2.6e-8 |
  | 100000 s까지 구간 1개 | 8.11e-8 | 4.0e-7 |

  0.25 s부터 10,000 s까지 3 K 고르게 가열한 단열 카드(시각 0, 0.25, 0.75, 1, 1.5, 2, 10,000 s)는
  4.4e-8로 읽히고, 최대 \|T − T_exact\| = 2.7e-7 K입니다. 이 값들은 BLAS 커널에 따라 움직입니다.
  OpenBLAS의 Haswell이나 Zen 커널에서는 마지막 행이 3.2e-7로 읽힙니다(2026-12-01).
- 자기 흐름이 작은 구간은 실행의 가장 큰 흐름에 견주어 재므로, 그 구간의 큰 상대 오차가 작게 읽힐 수
  있습니다. 식어 가는 실행에서 총 열률이 D의 1e-6 이하가 되는 첫 구간은 구간 30입니다(1.489–1.885 s,
  D_k / D = 2.77e-7). 거기에 그 구간 총 열률의 1 %만큼 오차를 넣으면 2.77e-9로 읽힙니다.
- 그러니 이 키는 각 구간 자체의 정확도가 아니라, 가장 큰 흐름의 척도에서 본 실행 전체의 균형을 검사합니다.
  한 구간을 그 자체로 판단하려면 W 단위의 `heat_rate_imbalance`를 `outward_heat_rate_by_boundary`의 경계
  열률과 견주어 읽으세요.

`fields.npz`에 들어 있는 배열:

| 배열 | 모양 | 단위 | 위치 |
|---|---|---|---|
| `node_coordinates` | (N, 3) | m | 절점 |
| `tetrahedra` | (T, 4) | — | 사면체 연결 |
| `tetrahedron_regions` | (T,) | — | `region_names`의 번호 |
| `time` | (S,) | s | study 시각 |
| `temperature` | (S, N) | K | 절점 |
| `stored_heat` | (S,) | J | 영역 전체 |
| `generated_heat_rate`, `reaction_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate`, `heat_storage_rate`, `residual_heat_rate` | (S − 1, N) | W | 절점, 구간마다 |
| `prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | 지정 절점 |
| `outward_radiative_heat_rate` | (S − 1, N) | W | 절점, 구간별. `radiation`이 있을 때만 |

`results.save_fields: false`이면 `fields.npz`를 저장하지 않습니다. `simcase export`는 아직 이 배치를 받지 않습니다.

## 검증

Linux에서 측정했습니다(2026-11-29). `tests/simcase/test_thermal_transient3d.py`는 풀 리퀘스트에서,
`tests/simcase/test_thermal_transient3d_main.py`는 main 푸시와 수동 실행 때 `geometry3d-full` 작업에서 돕니다.
그 파일은 매 실행마다 기준값도 검사합니다. 열원을 계속 켠 급수는 정확한 정상 분포 Q z (L − z)/(2k)에 최댓값의 1e-9
이내로 다가갑니다.
카드 1은 40 µm의 Studio 카드 문서 "Via in a layer stack (3D heat)"에서, 테스트가 읽는 대로 비아 메시 제어를 뺀 것입니다(meshloom 경로, 절점 1,551개, 사면체
6,774개). 테스트가 열용량 1.66e6(Si), 1.75e6(SiO2), 3.45e6(Cu) J/(m³ K)를 더합니다. 측정 열은 Linux x86-64, 고정한 환경(2026-11-29)에서 본 관찰값이고, 각 검사의
게이트는 기준 열입니다.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| TH1 | E1(슬래브 층 세 개, extrude)과 카드 1(meshloom)을 `simcase.run`으로, `build_thermal3d_mesh` + `solve_transient_heat_3d`를 직접 부른 것과 비교. `mesh3d_from_arrays`로 다시 읽은 메시에서 `solve_transient_thermal3d`로도 비교 | 절점, 사면체, 온도(S × N), 저장 열의 SHA-256이 같음 | 두 경로 모두, 다시 읽은 메시에서도 같음 |
| TH2 | 카드 1, 모든 면 단열, 0.25–1 s에 Q_r = 4 K/s × C_r, 시각 0, 0.25, 0.75, 1, 1.5, 2 s, 정확한 균일 상승과 비교 | 최대 \|T − T_exact\| ≤ 1e-10 K, 저장 열 증분 상대 오차 ≤ 1e-9 | 6.8e-12 K, 2.6e-12 |
| TH3(main) | 위의 막대, h = 0.05, 0.025, 0.0125 m, Δt = 1/16 s로 7 s까지, [히터 펄스](../galerkin/transient_heater_3d.md#독립-슬래브-해)의 푸리에 급수와 비교 | 0.0125 m에서 전체 이력 오차 ≤ 최댓값의 6 %(게이트), 그리고 감소 | 2.3955 %, 0.4508 %, 0.7437 %: 6 % 조건은 통과. 감소 조건은 첫 측정에서 **실패**했고 실패로 기록된 채 남음 |
| TH3t(main) | h = 0.0125 m 막대, 열원을 0.5–2.5 s에 켬, [0, 3.5] s에서 Δt = 1/8, 1/16, 1/32 s(시각 29, 57, 113개), 같은 급수와 비교 | Δt가 줄면 전체 이력 오차가 감소, 1/16 s에서 1/32 s까지 관측 차수 ≥ 0.8 | 최댓값의 1.6599 %, 0.7437 %, 0.2778 %, 차수 1.42 |
| TH4 | 카드 1, 열원 항상 켬, 10 s까지 등비 시각 200개, 같은 문서의 `thermal.steady3d`와 비교 | 최대 \|T(10 s) − T_steady\| ≤ 1e-6 K(측정이 아니라 추론으로 정한 기준) | 3.3e-12 K(T_steady 최대 1127.33 K) |
| TH5 | 카드 1(`z0` 고정, `x0` 열유속, `z1` 대류, 창)과 0.025 m 막대의 모든 구간 | \|ΔH − Δt Σ(생성 + 반력 − 바깥)\| ≤ 1e-9 Δt Σ\|항\| | 8.9e-13, 5.5e-12. 막대의 창 이전 16개 구간은 흐름이 없고 결함이 0 |
| NK1 | 카드 1, `domain.z1`과 그것의 선택에 열유속 1e6 W/m² 또는 대류(1e4 W/(m² K), 400 K), 같은 문서를 `z1`로 쓴 것과 비교 | 절점, 사면체, 온도, 저장 열의 SHA-256이 같고 경계별 열률이 같음 | 네 경우 모두 같음 |
| NK2 | 일반 태그가 없는 면: 카드 2의 `via.top`(builder)과 빈 배경 속 사다리꼴 extrude의 `tz.right`(meshloom), 나머지는 단열, 열원 없음. 열유속 q를 H(t) − H(0) = q A t와 비교(A는 기하로 찾은 바깥 삼각형 넓이의 합). 300 K에서 400 K로의 대류를 k = 1e4 W/(m K)에서 집중 후방 오일러 이력과 비교 | 열유속: 상대 1e-9. 대류: 최대 \|T − T_lumped\| ≤ (h L / k)(T_a − T_0), L은 도메인 대각선 | 열유속 4.3e-15, 8.1e-14. 대류 2.2e-3 K(기준 3.0e-2 K), 1.1e-2 K(기준 1.4e-1 K) |
| NK3 | 고정 온도나 다른 이름이 가진 면의 이름 네 가지, 두 맵에 모두 있는 이름 하나 | 코드, 경로, 문구. 두 맵 실행은 `z1`로 쓴 실행과 같음 | 적은 대로 |
| TH8 | 위의 거부 여섯 가지 | 문구, 코드, 경로 | 적은 대로. 크기 거부는 2.1 mm 막대(절점 105,633개)에서 풀기 전에 검사 |
| `I-STEP-SIZES` | 시각 `linspace(0, 1, 11)`과 i/16 s, 0.02, 0.035, 0.05 s 순환(99 구간), [0, 1/16, 2/16, 4/16] s, 0과 1e-3에서 4 s까지 등비 시각 49개 | 없음, 없음, 그다음은 수가 galerkin 계획과 같은 진단 정확히 하나: (3, 3, 3), (2, 2, 2), (49, 49, 4). 순환을 실행하면 3번 분해함 | 적은 대로 |

TH3의 "감소" 조건은 첫 측정에서 실패했고, 실패로 기록된 채 남습니다
(2026-11-29; TH3t는 측정 전에 정함). 테스트는 세 값을 출력하고 6 % 조건만 게이트로 두며,
그 조건은 0.74 %로 지킵니다. Δt = 1/16 s에서는 후진 오일러의 지연이 꺼지는 순간에 약 0.7 %를 남깁니다.
0.025 m에서는 부호가 반대인 공간 오차가 그 일부를 상쇄합니다. 공간 세분화 검사에서 시간 간격을 고정하면 이 둘을
가를 수 없습니다. 공간 수렴은 TH1(이 종류가 galerkin과 비트까지 같음)과 galerkin 자체의 [히터 펄스 게이트](../galerkin/transient_heater_3d.md#독립-슬래브-해)에
기댑니다.

TH3t는 TH3 뒤에 정했고, 어떤 시간 간격도 측정한 적이 없도록 펄스를 0.5–2.5 s로 옮겼습니다. 막대는 정지 상태에서
시작하고, 0.5 s는 집합의 모든 Δt에서 간격의 정수배입니다. 따라서 이산 해와 정확한 해가 시간에서 옮겨질 뿐이므로
TH3t의 1/16 s 값은 TH3의 0.0125 m 값(0.7437 %)과 같습니다. 1/8 s와 1/32 s 값은 실행 전에 본 적이 없습니다.

## 받아들인 결과가 보장하는 것

결과를 돌려주기 전에 `simcase.transient_checks.check_transient_result`가 다음이면 거부합니다.
1. 풀이 온도가 유한하지 않음(`physics.<n>`의 `E-CONTRACT`);
2. 풀이 온도가 0 K 이하(`physics.<n>`의 `E-TEMPERATURE-NONPOSITIVE`);
3. 구간의 에너지 불균형이 만드는 온도 수준 오차가 실행의 가장 높은 온도의 1e-6을 넘음(`study.time`의
   `E-CONTRACT`. 구간, 오차, 한도를 K로 적음).

구간 k의 수준 오차는 e_k = |imbalance_k| / S_k (K)입니다. 그 구간의 불균형이 모든 자유 절점의 균일한
이동으로 치를 크기입니다. S_k는 구간 동안 모든 자유 절점을 1 K 올리는 열률, 즉 자유 열용량 / Δt_k + 자유
절점 사이의 대류 + 고정 절점으로의 전도이며 `galerkin.transient_heat3d.uniform_shift_terms`에서 옵니다. 열을
빼내는 곳이 없으면 S_k는 간격으로 나눈 열용량이어서 긴 간격의 불균형이 크게 셉니다. 고정 온도나 대류 면은
수준을 붙잡으므로 S_k는 적어도 그 컨덕턴스입니다. 보고하는 키와 결과 형식은 바뀌지 않습니다.

잰 e/T_max(Linux x86-64, 2026-12-01; 기본 커널, 괄호 안은 OpenBLAS Haswell 커널), `z0`로 들어오는 1e3 W/m²
말고는 단열한 히터 막대, 구간 하나 [0, t]:

| t | 열을 빼내는 곳 없음 | 저장 열의 상대 오차 | `z1`에 대류(h = 20 W/(m² K)) |
|---|---|---|---|
| 1e3 s | 1.3e-12 (8.1e-14) | 1.4e-12 | 4.2e-15 |
| 1e6 s | 1.2e-9 (5.0e-10) | 1.2e-9 | 6.6e-15 |
| 1e9 s | 9.4e-7 (9.3e-7) | 9.4e-7 | 0 |
| 1e12 s | 1.0e-3 (2.4e-3), 거부 | 1.0e-3 | 2.5e-15 |
| 1e13 s | 3.8e-2 (2.9e-2), 거부 | 4.0e-2 | 9.6e-15 |
| 1e15 s | 거부(0 K 아래, Haswell에서는 0.92) | 1.8 | 5.2e-15 |

열을 빼내는 곳이 없으면 이 측정은 한 구간의 저장 열 상대 오차와 같으므로, 받아들인 결과의 각 구간은 이런
식으로 수준의 약 1e-6 이상을 잃지 않았습니다. 구간들의 손실은 더해집니다. Linux x86-64, Python 3.12.3,
2026-12-01에 잰 값: 열원 없이 `z0`로 1e3 W/m²가 들어오고 `z1`로 나가며 열을 빼내는 곳이 없는 히터 막대(h =
0.025 m)를 1e10 s 구간 199개로 풀면, 구간마다 가장 큰 e/T_max 9.6e-7로 받아들여지지만 평균 온도는 정확한 값
300 K에서 0.0116 K, 곧 T_max(350.0 K)의 3.3e-5만큼 움직였습니다. OpenBLAS의 Haswell 커널에서는 같은 실행이
1.48e12 s부터 1.49e12 s까지의 구간에서 거부됩니다. `test_thermal_transient3d.py`와 `test_thermal_transient3d_main.py`의 결과 52개에서(Linux x86-64,
Python 3.12.3, 2026-12-01) 가장 큰 값은 기본 커널과 numpy 기준선에서 9.4e-13, OpenBLAS Haswell 커널에서
1.9e-12입니다. 한도에 다가가도록 고른 `test_transient_checks.py`의 긴 구간은 1.2e-9(Haswell에서 5.0e-10)에
이릅니다. 알려진 빈틈: 이 측정은 균일한 이동만 봅니다. 열을 빼내는 곳이나 고정
온도에 약하게 묶인 부분은 보이는 것보다 많이 잃을 수 있으므로, 이것은 수준을 잃는 경우에 대한 방어이지
정확도 보장이 아닙니다.

## 제한 사항

- **층 쌓기 표본은 요소 크기로 세분한 기준을 썼고**, 그러면 얇은 층에 요소가 하나만 남을 수 있습니다. 판정 뒤 일차원 해로 다시
  읽으니 앞선 표본의 일차원 쌓기 85건 중 4건이 갈래를 바꿨고, 경고 없이 틀린 실행으로 바뀐 것은 없었습니다. 과도 표본의 32건은
  틀린 10건이 모두 경고했고 맞은 20건은 경고하지 않았습니다. 옆면을 잡거나 식힌 39건은 일차원이 아니어서 다시 읽지 않았습니다.
- 모서리나 꼭짓점으로만 닿은 물체가 흘려 보내는 열은 메시에 따라 다르며, `W-CONTACT-WITHOUT-AREA`가 실행에 한 번
  [알립니다](thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체).
- 풀이 거부는 galerkin의 문장을 galerkin이 준 그대로 인용합니다. 그 문장은 문서의 경로와 재료 대신 솔버의 인자와
  영역을 댈 수 있습니다(예: 구성 요소 배경의 재료에 대해 `electrical_conductivity['background']`).
- **균형 검사는 구간마다 온도 수준을 지키며, 모든 변화를 지키지는 않습니다.** 구간의 에너지 불균형이 실행의
  가장 높은 온도의 1e-6을 넘는 균일한 온도 오차에 해당하면 거부합니다. 그보다 작은 변화는 보지 못합니다.
  Linux x86-64에서 본 값(2026-12-01, 기본 커널과 OpenBLAS Haswell 커널 모두): 사방을 단열하고 1000 W/m³로
  가열한(정확한 상승률 1 K/s) 히터 막대에 열전도율 1e300 W/(m K)와 구간 하나 1e-9 s를 주면, 정확한 답
  300.000000001 K 대신 300 K를 돌려줍니다. 구간의 열용량 항이 전도 항의 반올림보다 작고, 물체에 고정 온도도
  대류도 없을 때 이렇게 됩니다. 같은 물체를 0.5 s로 풀면 0.5 K 상승을 잃고 거부됩니다. 구간마다 한도 아래인
  오차가 여러 구간에 걸쳐 쌓일 수도 있습니다.
- **열을 빼내는 곳이 없으면 긴 구간에서 온도 수준의 자릿수를 잃습니다.** 고정 온도도 대류도 없으면 수준을 붙잡는
  것이 없어서, 물체가 열을 저장하는 시간보다 훨씬 긴 후진 오일러 구간 하나는 거의 특이한 계를 풉니다. 히터
  막대(0.05 × 0.05 × 0.2 m, k = 2 W/(m K), C = 1000 J/(m³ K), 저장 시간 L²C/k = 20 s)를 `z0`로 들어오는
  1e3 W/m² 말고는 단열하고 구간 하나 [0, t]로 풀어 Linux x86-64에서 잰 값(2026-11-29): 저장 열의 상대 오차는
  t = 1e3 s에서 1.4e-12, 1e6 s에서 1.2e-9, 1e9 s에서 9.4e-7, 1e12 s에서 1.0e-3, 1e13 s에서 4.0e-2입니다.
  1e15 s에서는 수준을 잃습니다. 기본 커널은 약 -3.8e15 K, OpenBLAS의 Haswell 커널은 약 +6.0e16 K를 돌려줍니다.
  가장 높은 온도의 1e-6을 넘는 수준 오차는 거부합니다([받아들인 결과가 보장하는 것](#받아들인-결과가-보장하는-것)).
  그 아래에서는 그 비율쯤까지 알리지 않고 잃습니다. `z1`에 대류가 있으면 같은 구간이 반올림 수준까지 맞습니다.
- **고정 온도나 열을 빼내는 곳에 약하게 묶인 부분은 검사가 보이는 것보다 더 잃을 수 있습니다.** 검사는 모든 자유
  절점의 균일한 이동만 봅니다. Linux x86-64, Python 3.12.3, 2026-12-01에 잰 값: 0.05 m 정사각형 안의 세 층,
  0.1 m(k = 400 W/(m K), C = 1e6 J/(m³ K)), 0.1 m(k = 4e-6 W/(m K), C = 1e3 J/(m³ K)), 첫 층과 같은 0.1 m,
  h = 0.025 m, `z0`를 300 K로 고정, 전체에 1e3 W/m³, 구간 하나 1e12 s. e/T_max = 3.6e-15로 받아들여지지만, 풀이
  온도는 그 후진 오일러 걸음의 정확한 해와 T_max의 5.1e-7만큼(OpenBLAS Haswell 커널에서 4.4e-7) 다릅니다. 가운데
  층을 1 mm 두께에 k = 4e-10 W/(m K)로 두면 차이는 T_max의 1.6e-5(7.1e-6)입니다. 다른 측정은 더하지 않습니다.
- **v1에서는 문서마다 고정 온도 값이 하나입니다.** galerkin은 t = 0에서 초기 온도가 모든 고정 온도와 같기를
  요구하고, 초기 온도는 균일합니다. 따라서 한 문서의 모든 `prescribed_temperature`가 같은 값입니다.
- **열유속 이력이 없습니다.** galerkin의 3D 과도 솔버는 온도와 절점 열률을 돌려주고 사면체마다의 열유속은
  돌려주지 않으므로, `fields.npz`에 `heat_flux`가 없습니다.
- **너무 짧은 단계.** 한 단계 동안 열이 요소 하나를 지나지 못하면 온도가 주어진 모든 온도 밖으로 나갑니다. 실행이
  `W-TRANSIENT-OVERSHOOT`로 경고합니다([2D 문서](thermal_transient2d.md#경계-표본과-초기-일치)).
- **너무 긴 단계.** 실행이 이웃한 단계에서 시간 오차를 어림해, 온도 폭의 2.5 %를 넘으면 `W-TIME-STEP`으로
  경고합니다([2D 문서](thermal_transient2d.md#긴-단계의-시간-오차)).
- **초기 온도는 균일한 값만 받습니다.** 아핀 초기장이나 절점별 초기장은 없습니다.
- **시간 간격마다 분해가 하나씩입니다.** galerkin은 반올림만 다른 간격을 하나로 세어 서로 다른 시간 간격마다
  분해하고, 한 번에 보관하는 분해 수를 제한합니다. `linspace` 시각은 간격 하나이고, 등비 시각은 구간 수만큼
  간격이 있습니다. `I-STEP-SIZES`가 그 수를 알립니다. 2026-12-01에 한 기계(Linux x86_64, Intel Xeon 2.10 GHz,
  Python 3.12.3, BLAS 스레드 하나)에서 관측한 값: 등비 시각 200개인 카드 1(TH4: 절점 1,551개, 간격 199개, 분해
  199번, 최대 4개 보관)의 최대 RSS는 130.1 MiB로, 실행 전 프로세스보다 31.6 MiB 많았습니다. 메모리와 시간은 어떤
  테스트도 확인하지 않으며 기계마다 다릅니다.
- 고정 온도, 열유속, 대류, 물성은 시간에 따라 바뀌지 않습니다. 열원은 창에 따라 한 번 켜지고 꺼집니다. 복사는
  주변으로의 복사만 받습니다([복사](#복사)). 면 사이 복사와 자연대류는 없습니다. [다중물리 문서의 과도 연구](multiphysics_document.md#켜고-끄는-전류)에서는
  전류가 이 열을 데우고, 이 열이 열응력으로 이어집니다. `simcase export`는 이 배치를 지원하지 않는다며 거부합니다.
