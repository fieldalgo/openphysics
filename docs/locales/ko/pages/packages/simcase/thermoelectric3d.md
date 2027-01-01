# 3D 구성 요소의 열전 냉각기와 발전 소자

[English](../../../../../packages/simcase/thermoelectric3d.md) | **한국어**

[문서 홈](../../index.md)

`thermoelectric.steady3d`와 `thermoelectric.transient3d`는 버전 1 형상 블록의 `3d` 구성 요소 하나에서 직류 전도와
열전도를 함께 풀며, 제베크·펠티에·톰슨 효과를 넣습니다. 식과 풀이는 [galerkin의 것](../galerkin/thermoelectric3d.md)이고,
형상, 메시 경로, 경계 이름은 [`joule.steady3d`](joule_steady3d.md)와 같습니다. [Studio](studio_3d.md#열전-소자)가
두 종류를 열고 실행합니다.

```json
{
  "openphysics": "0.3",
  "name": "One cooler leg",
  "geometry": {"version": 1, "components": {"leg": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 0.4, "ymin": 0, "ymax": 0.4, "zmin": 0, "zmax": 1.6},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "leg", "thickness": 1.6, "material": "p_type"}]}]}}},
  "materials": {"p_type": {
    "electrical_conductivity": "1000 S/cm", "thermal_conductivity": "1.5 W/(m K)",
    "seebeck_coefficient": "200 uV/K"}},
  "physics": {"cooler": {
    "type": "thermoelectric.steady3d",
    "inward_current": {"z0": "0.4 A"},
    "prescribed_electric_potential": {"z1": "0 V"},
    "prescribed_temperature": {"z1": "300 K"},
    "initial_temperature": "300 K",
    "iteration": {"temperature_tolerance": "1e-6 K"}}},
  "mesh": {"element_size": "0.1 mm"}
}
```

```python
from simcase import Document, run
result = run(Document.load("cooler.json"))
result.temperature, result.electric_potential       # (N,) K와 V, 과도의 온도는 (S, N)
result.balance()["outward_heat_rate_by_boundary"]   # 이름별 W, 물체에서 나가면 양수
result.save("out/")
```

`simcase.solve_thermoelectric3d(doc, mesh)`는 `build_thermal3d_mesh`가 만든 메시에서 문서를 풉니다.

예제(설명용으로 어림한 재료 값이며 제품 자료가 아닙니다):

- [`thermoelectric_couple_cooler.json`](../../../../../../examples/simcase/thermoelectric_couple_cooler.json): 구리 패드와
  구리 다리판 사이의 n형·p형 다리, 3 A, 다리판이 30 K 더 차가움
- [`thermoelectric_generator_leg.json`](../../../../../../examples/simcase/thermoelectric_generator_leg.json): 300 K와
  200 °C 사이에서 20 mΩ 저항에 전력을 주는 다리, 세 물성 모두 표
- [`thermoelectric_pulse_cooling.json`](../../../../../../examples/simcase/thermoelectric_pulse_cooling.json): 전류를 잠깐
  키워 다리 끝을 정상 상태의 최저 온도보다 더 차갑게 하는 펄스
- [`thermoelectric_contact_cooling.json`](../../../../../../examples/simcase/thermoelectric_contact_cooling.json): 다리 위
  구리판과 [접촉 저항](#접촉-저항). 최저 온도가 230 K에서 260 K로 올라감

## 부호

요약에는 아래 문장이 `current_sign`, `outward_sign`, `power_sign`으로, 접촉이 있으면 `contact_sign`으로도 들어 있습니다(영문).

- **전류:** `inward_current`는 **모델로 들어가면** 양수입니다.
- **열:** `outward_heat_rate_by_boundary`와 `outward_heat_rate`는 **물체에서 나가면** 양수입니다. 따라서 냉각기가 찬 쪽에서
  빼내는 열은 찬 경계의 값에 **음의 부호를 붙인 것**입니다. 단자의 값에는 제베크 계수가 0인 도선과 맞닿는 면의 펠티에
  열이 들어 있습니다.
- **전력:** `inward_electric_power`는 모델로 들어가면 양수이므로 발전 소자에서는 음수입니다.
- **접촉:** `contact_current`는 `between`의 첫 영역에서 둘째 영역으로 흐르면 양수입니다. `contact_heat_rate`는 그쪽에서 접촉으로
  나가는 전체 열이며, 접촉 줄열은 양쪽에 절반씩 생깁니다.

제베크 계수가 양수(p형)이면 전류가 **들어가는** 끝이 식고 나가는 끝이 뜨거워집니다. 음수(n형)이면 반대입니다.

열은 줄열, 펠티에 열, 톰슨 열로 **나누지 않습니다**. 풀이가 주는 것은 전체 열유속 q = −k∇T + S T J뿐입니다. 요약에는 성능 계수도
없습니다. 어느 쪽을 차게 하려는지에 따라 달라지기 때문입니다. 냉각기라면 찬 쪽에서 빼낸 열을 `inward_electric_power`로
나눈 값이며, Studio는 고른 쪽의 값을 보여 줍니다.

## 키

| 키 | 뜻 |
|---|---|
| `physics.<n>.prescribed_electric_potential` | `{경계 이름: V}`, 하나 이상. 떨어진 물체마다 직접 또는 저항을 거쳐 하나가 필요 |
| `physics.<n>.inward_current` | `{경계 이름: 전체 A}`, 모델로 들어가면 양수. 그 면은 등전위이고 전압은 풀이에서 나옴. 과도에서는 계단 전류도 가능([아래](#과도)) |
| `physics.<n>.external_resistor` | `{"boundaries": [이름, 이름], "resistance": "0.1 Ohm"}`: 물체 밖의 저항 하나 |
| `physics.<n>.prescribed_temperature` | `{경계 이름: 온도}` |
| `physics.<n>.inward_heat_flux` | `{경계 이름: W/m²}`, 물체로 들어가면 양수. 펠티에 몫을 포함한 **전체** 열유속 |
| `physics.<n>.convection` | `{경계 이름: {"heat_transfer_coefficient", "ambient_temperature"}}` |
| `physics.<n>.contact` | `{접촉 이름: {"between": [영역, 영역], "electrical_contact_conductance", "thermal_contact_conductance"}}`([아래](#접촉-저항)) |
| `physics.<n>.initial_temperature` | 필수: 정상 반복의 시작값, 과도에서는 균일한 처음 온도 |
| `physics.<n>.iteration` | Newton 반복의 `temperature_tolerance`(필수)와 `iteration_limit`(50, 1~1000) |
| `materials.<m>.seebeck_coefficient` | 부호는 어느 쪽이든 가능, 예: `"200 uV/K"`. 상수나 `temperature_table`. 금속 접점이나 절연체는 `"0 V/K"`로 적을 수 있음. 빠진 값을 짐작하지 않음 |
| `materials.<m>.electrical_conductivity` | 상수, `temperature_table`, 또는 [`linear_resistivity`](joule_steady3d.md) |
| `materials.<m>.thermal_conductivity` | 상수나 `temperature_table` |
| `materials.<m>.volumetric_heat_capacity` | 과도에서만, 필수: 상수 하나 |
| `mesh.element_size` | 필수 |

전기 조건이 없는 면은 절연이고 열 조건이 없는 면은 단열입니다. 각각 `I-DEFAULT-BOUNDARY`로 한 번 알립니다. 두 장이 메시 하나를
쓰고 면마다 이름은 하나이므로, 한 면의 단자와 열 조건은 같은 이름으로 적으십시오. 맞닿은 영역은 사이에 접촉을 두지 않으면 완전히 결합된 것으로 봅니다.

## 접촉 저항

```json
"contact": {"solder": {"between": ["pad", "leg"],
                       "electrical_contact_conductance": "1e8 S/m^2",
                       "thermal_contact_conductance": "5e4 W/(m^2 K)"}}
```

접촉은 두 영역의 경계 **전체**를 두께 없는 층으로 덮습니다([모델](../galerkin/thermoelectric3d.md#접촉-저항)). 두 전도도는 모두
필수이고 0보다 커야 합니다. `electrical_contact_conductance`는 면적당 접촉 저항(ρc)의 역수입니다. 1e-6 Ω cm²는 `"1e6 S/cm^2"`입니다.
영역 이름은 요약의 `regions`에 나오는 이름입니다. meshloom 경로에서는 형상 요소(feature), 층만 있는 압출 경로에서는
**재료** 이름입니다. 압출 경로에서 재료가 같은 두 층은 한 영역이므로, 그 사이에 접촉을 두려면 같은 재료를 두 이름으로 적으십시오.

접촉에서는 온도와 전위가 끊어지므로, 푸는 메시는 접촉 양쪽에 절점을 하나씩 가집니다. `fields.npz`에는 그 메시가 들어가며, 경계의
절점은 같은 좌표에 두 번 나옵니다. 메시의 나머지는 그대로입니다.

셋째 영역이 양쪽에 모두 결합되어 있으면 접촉의 모서리에서 양쪽 온도가 하나로 묶입니다. 풀이가 이를 받지 않으므로 그 영역의 이름을 들어
거부합니다. 그 영역과 둘 중 하나의 사이에도 접촉을 두십시오.

## 온도 표

```json
"seebeck_coefficient": {"model": "temperature_table",
  "temperature": {"unit": "K", "values": [250, 300, 350, 400]},
  "values": {"unit": "uV/K", "values": [180, 200, 215, 222]}}
```

점 사이는 직선입니다([표 자체의 규칙](thermal_conductivity_table.md)). 전도도를 physmat 기록으로 적으면
(`"thermal_conductivity": "physmat:copper_vs_temperature"`, `"electrical_conductivity": "physmat:copper_vs_temperature"`)
기록이 정한 대로 읽습니다. 열전도도는 기록의 점 사이가 직선이고, 전기 전도도는 [`joule.steady3d`](joule_steady3d.md)처럼
1/σ가 점 사이에서 직선입니다. **표 밖의 온도는 외삽하지 않고 거부합니다**
(`E-OUTSIDE-VALID`). 처음 온도와 지정 온도는 풀기 전에, 반복이 닿은 온도는 풀이 중에 확인합니다. 거부는 그 물성 자리에서
범위와 온도를 밝힙니다.

식에는 절대온도가 필요합니다. 섭씨는 단위와 함께 `"25 degC"`로 적으면 읽을 때 바꿉니다. 거부한 온도가 섭씨로는 표 안에 드는
값이면 거부 문구가 그렇게 말합니다.

> 25 K lies outside the 290 to 315 K of material leg's seebeck_coefficient; the property is not extrapolated. 25 K would
> be inside the range as 25 degC: write a temperature in degrees Celsius with its unit, "25 degC".

풀이가 닿은 온도만으로는 그렇게 말하지 않습니다. 주위 온도는 표 밖이어도 되므로, 풀이가 표를 벗어났을 때 섭씨를 켈빈으로 적은
것으로 보이는 주위 온도가 있으면 그 자리를 밝힙니다.

물성이 모두 상수이면 범위가 없으므로 `"25 K"`는 25 K로 풉니다.

## 과도

`thermoelectric.transient3d`는 `study`로 `{"type": "transient", "time": {"unit": "s", "values": [...]}}`를 받습니다. 시각은
증가하는 2~1000개입니다. 시간 적분은 후진 오일러이고, 전위는 지연 없이 온도를 따라갑니다. 전류는 계단으로 줄 수 있습니다.

```json
"inward_current": {"z0": {"times": {"unit": "s", "values": [0, 10, 10.5]},
                          "values": {"unit": "mA", "values": [450, 1100, 450]}}}
```

각 값은 자기 시각부터 다음 시각까지 유지됩니다. 첫 시각은 첫 study 시각이고 나머지도 모두 study 시각이어야 하므로, 한 구간에
두 값이 걸리지 않습니다. 지정 온도는 첫 study 시각부터 유지되고, 나머지 절점은 `initial_temperature`에서 시작합니다. 전류가
바뀐 직후 단열된 끝의 온도는 √t로 변하므로 그곳에는 짧은 구간을 두십시오.

### 긴 단계

실행은 자기 단계가 온도에 남기는 오차를 어림해, 온도 폭(시작·지정·주위 온도 포함)의 2.5 %를 넘으면 `study.time`에 **`W-TIME-STEP`**을 더합니다. 과도 열 문서와
같습니다([방법](thermal_transient2d.md#긴-단계의-시간-오차)). 메시지는 시각, 크기, 더 짧은 단계를 줍니다. 어림은 계단 전류의 시각마다 새로 시작합니다.
`physics.<n>.accept`에 이 코드를 쓰면 경고를 확인한 것으로 봅니다. 해는 바꾸지 않습니다.

기준은 코드 전에 등록했습니다(2026-12-24). `joule.transient3d`와 이 형식을 함께 쟀습니다. 사례는 재료 하나나 둘인 1 µm–1 m의 무작위 막대이고, σ는 상수이거나 온도에 따라
변하며, 지정 온도·대류·냉각 없음, 켜고 끄는 전류, 접촉이 섞여 있습니다. 참 오차는 같은 메시에서 단계를 4배와 8배로 나눈 풀이를 외삽해 구합니다. 처음 115개는 단계가 1–40개입니다. 단계가 15–120개인
100개는 처음 것을 판정한 뒤에 더 등록했습니다.

| 기준 | 단계 1–40개 | 단계 15–120개 |
|---|---|---|
| 5 % 넘게 틀리고도 전에는 말이 없던 문서 | 115개 중 55개 | 100개 중 21개 |
| 그 문서마다 경고 | 55개 중 55개: 충족 | 21개 중 21개: 충족 |
| 1 % 아래에는 경고 없음 | 13개 중 1개 경고: **등록했으나 미충족** | 28개 중 0개 경고: 충족 |
| 1 %를 넘는 오차에서 어림이 실제의 0.5–2배인 것이 85 % 이상 | 102개 중 74개: **등록했으나 미충족** | 72개 중 66개: 충족 |
| 권한 단계로 풀면 오차가 5 % 아래 | 87개 중 10개가 넘음, 11 %까지. 모두 다시 경고함: **등록했으나 미충족** | 재지 않음 |
| 어림에 드는 시간이 실행의 2 % 이하 | 1.6 % 이하: 충족. 바쁜 기계에서 되풀이할 때 한 번 4.3 % | 0.7 % 이하: 충족 |

- **한계: 단계가 하나에서 셋일 때.** 0.5–2배를 벗어난 어림은 모두 큰 쪽이고, 대부분 실행 전체나 두 전환 사이의 단계가 하나에서 셋입니다. 헛경고 하나는 냉각 없는 막대를 한 단계로 푼
  경우입니다. 후진 오일러는 고른 발열을 정확히 풉니다.
- **한계: 권하는 단계**는 오차가 단계에 비례해 준다고 봅니다. 5 %를 넘은 열 개는 모두 지정 온도가 있습니다. 그 가운데 자세히 본 다섯(사후)에서는 오차가 시작 직후의
  새 단계 셋 안에 있고, 다섯째 단계 뒤에는 4.4 % 이하입니다. 시작 직후에는 단계를 더 짧게 하고, 다시 풀어 경고가 사라지는지 보십시오.
- **모든 단계가 권하는 만큼 짧을 필요는 없습니다.** 그 단계로 실행 전체를 고르게 나누면 문서가 받는 시각의 수를 넘을 수 있습니다. `joule.transient3d`와 `thermal.transient3d`는 200개, 이 형식은
  1000개입니다. 메시지가 말하는 시각까지만 그렇게 하고, 변화가 느려지는 곳에서는 단계를 늘리고, 전류가 바뀔 때마다 다시 짧게 시작하십시오. 예제
  [`thermoelectric_pulse_cooling.json`](../../../../../../examples/simcase/thermoelectric_pulse_cooling.json)이 그렇게 68단계를 씁니다. 가장 짧은 단계로 고르게 나누면 7,000개가 듭니다.

독립 검토(2026-12-24)는 접촉이 있는 98개를 포함한 다른 문서 459개로 쟀습니다. 5 %를 넘는 오차 232개를 모두 경고했고, 1 % 아래 60개 가운데 4개를 경고했습니다. 권하는 단계로 고르게 나누면
333개 가운데 30개가 5 %를 넘었고(14 %까지), 30개 모두 다시 경고했습니다.

## 결과

`summary.json`의 `result_format`은 `thermoelectric.steady3d-result-v1` 또는 `thermoelectric.transient3d-result-v1`입니다.
읽은 입력, 영역, 부호 문장, `minimum_temperature`, `maximum_temperature`(과도에서는 study 시각마다, 위치와 `stored_heat`
포함), `balance`를 담습니다. 과도의 `balance`는 항목마다 구간별 값입니다.

| `balance` 키 | 단위 | 뜻 |
|---|---|---|
| `terminal_electric_potential`, `inward_current` | V, A | 단자별 |
| `inward_electric_power` | W | 단자가 공급하는 전력 ΣVI |
| `resistor_power` | W | 외부 저항이 있을 때 그 소비 전력 |
| `contact_joule_power` | W | 접촉이 있을 때 모든 접촉의 줄열 |
| `outward_heat_rate_by_boundary` | W | 열 조건이 있는 이름별. 모서리를 함께 쓰는 지정 온도는 [`thermal.steady3d`](thermal_steady3d.md)처럼 나눔 |
| `outward_heat_rate` | W | 그 합 |
| `heat_storage_rate` | W | 과도에서만 |
| `heat_rate_imbalance`, `relative_conservation_residual` | W, 1 | 에너지 수지. 1e-6을 넘는 결과는 거부 |
| `iteration_count` | 1 | Newton 걸음 수 |

접촉이 있으면 `contact`가 접촉마다 입력, `area`, `contact_current`를, 양쪽마다 최저·최고·면적 평균 온도와 `contact_heat_rate`를
줍니다. 이 열은 절점별로 나오므로 한 절점이 두 접촉에 속하면 요약에서 빼고, `fields.npz`에 절점별로 담습니다.

`fields.npz`에는 `node_coordinates` (N, 3), `tetrahedra` (T, 4), `tetrahedron_regions` (T,), `temperature`,
`electric_potential`과, 절점별 W인 `reaction_heat_rate`, `outward_convective_heat_rate`, `outward_prescribed_heat_rate`가
있습니다. 정상 파일에는 사면체의 `current_density`, `heat_flux` (T, 3)와 세 물성 (T,)도 있습니다. 과도 파일의 `time`은 (S,),
`temperature`는 (S, N), `stored_heat`는 (S,)이고, `electric_potential`, 열량, `heat_storage_rate`는 구간마다 한 줄인
(S − 1, N)입니다. `simcase export`는 아직 이 layout을 받지 않습니다.

## 크기와 정확도

`temperature_tolerance`는 반복을 멈추는 기준이지 정확도를 정하는 값이 아닙니다. 수렴한 결과의 오차는 메시에서, 과도에서는 시간
간격에서도 나오므로, 둘을 줄여 비교하십시오.

직접 풀이이므로 시간과 메모리가 메시보다 빠르게 늘어납니다. 정상, 상수 물성, 0.4 × 0.4 × 1.6 mm 다리, 압출 경로, 스레드 하나:

| `element_size` | 사면체 | 절점 | 시간 | 프로세스의 최대 메모리 |
|---|---|---|---|---|
| 0.05 mm | 24,576 | 4,785 | 8 s (Newton 3걸음) | 0.3 GB |
| 0.04 mm | 61,440 | 11,849 | 27 s (Newton 3걸음) | 0.6 GB |
| 0.025 mm | 196,608 | 35,425 | 16분 (Newton 5걸음, 다른 작업과 함께) | 3 GB |

물성 표, 접촉, 뭉툭한 모양은 재지 않았습니다. 이 가는 다리보다 정육면체에 가까운 모양은 같은 메시에도 메모리가 더 필요할 수
있습니다. 과도는 구간마다 이런 계를 여러 번 풉니다.

## 정상 상태가 없는 경우

전류의 열이 온도와 함께 늘면(전류를 줄 때 늘어나는 저항, 전압을 줄 때 줄어드는 저항, 줄어드는 열전도도) 정상 상태는 어느 전류나 전압에서 끝납니다. 선형
요소는 절점 사이의 온도 상승을 잃으므로 그 끝이 실제보다 높습니다. 저항이 e^(βθ)로 느는 다리는 길이 방향 요소가 2개이면 가장 큰 전류의 1.40배, 3개이면
1.10배, 4개이면 1.05배, 8개이면 1.01배까지 말없이 답을 받았습니다.

**`W-THERMAL-RUNAWAY`**(`physics.<name>.inward_current` 또는 `prescribed_electric_potential`)는 정상 풀이 뒤에, 이 메시에서의 끝이 요소 하나가 감추는
온도 상승의 몫에 견주어 가까우면 이를 알립니다. 정상 상태가 있는지를 판정하지는 않습니다. 전류 방향의 요소를 반으로 줄여도 답이 나오는지 보십시오. 결과는
그대로 돌려주고, `accept`가 경고를 확인한 것으로 봅니다. 과도 풀이는 검사하지 않습니다. 준 전류도, 준 전압의 차이도 없는 물체(외부 저항을 단 발전기, 단락)도
검사하지 않습니다.

주어진 두 온도 사이에 요소가 하나이면 자유로운 온도가 없어, 어떤 전류에서도 답에 온도 상승이 나타나지 않습니다. 감춰진 상승에 걸쳐 물성이 많이 바뀌면 경고가 이를
알립니다. 위의 다리에서는 가장 큰 전류의 0.65배부터입니다. **그 아래에서는 아무 말이 없습니다.** 전류 방향으로 요소를 8개 이상 쓰십시오. 아래에서 잰 다리는
요소가 2개 이상입니다.

기준은 코드보다 먼저 등록했습니다(2026-12-24). 무작위 다리입니다: 상수이거나 늘거나 줄어드는 σ(T)와 k(T), 양·음·0의 S, 일부는 구리 판이나 단열된 한쪽 끝,
길이 방향 요소 2~12개, 전류나 전압. 가장 큰 구동은 요소 32개로 구했습니다. 규칙의 상수는 다리 231개로 고르고 다른 316개와, 옆면에 대류가
있는 403개로 판정했습니다.

| 기준 | 측정 |
|---|---|
| 가장 큰 구동을 넘은 답 가운데 경고 없음이 5 % 이하 | 20개 중 0: 충족 |
| 그 0.9배 이하의 답 가운데 경고가 5 % 이하 | 42개 중 8: **등록했으나 미충족**. 8개 중 6개는 최고 온도 상승이 10~23 % 틀렸음 |
| 첫째 기준, 옆면에 대류가 있을 때 | 32개 중 0: 충족(표면의 변을 풀기 전에는 19) |
| 가장 큰 구동의 0.9배 이하의 답 가운데 경고가 5 % 이하, 옆면에 대류가 있을 때 | 44개 중 4: **등록했으나 미충족**. 최고 온도 상승이 0.6~20 % 틀렸음 |
| 저장되는 값이 그대로 | 다리 하나, 비트까지 같음: 충족 |
| 경고가 뜨는 배포 예제 없음 | 충족 |
| 시간 증가 25 % 이하 | 검사가 도는 곳에서 33~60 %, 그 밖에서 5 % 아래: **등록했으나 미충족** |

판정하지 않기로 한 0.9~1배에서는 59개 중 19개에, 옆면에 대류가 있을 때는 80개 중 24개에 경고가 떴습니다.

## 거친 메시

정상 문서는 메시가 거칠다고 경고하지 않습니다([정상 상태의 끝](#정상-상태가-없는-경우)에 대한 것만 있습니다). 선형 요소는 그 안의 온도 상승을 담지 못하므로, 다리의
길이 방향 요소가 하나나 둘이면 **최고 온도가 훨씬 낮게 나올 수 있습니다.** 열과 전압은 훨씬 잘 맞습니다. 절점의 수지에서 나오기 때문입니다.

오차의 크기는 무작위 문서 400개로 쟀습니다(돌리기 전에 등록, 2026-12-24). 다리 하나, 구리 판 사이의 다리, 두 재료를 이은 다리, 다리 둘의 쌍입니다. 저항은 상수이거나 온도에
따라 늘고, 전류는 냉각이 가장 큰 전류의 0.16~2.2배이며, 반대쪽 끝은 고정 온도, 대류, 단열입니다. 참조는 요소 크기를 1/4로 한 것이고, 참조가 정해진 322개를 셉니다.

| 다리의 길이 방향 요소 | 문서 | 온도의 최대 오차(온도 폭 기준) | 열(가장 큰 열 기준) | 전압 |
|---|---|---|---|---|
| 1 | 49 | 58 % | 8.9 % | 8.9 % |
| 2 | 60 | 18 % | 2.1 % | 7.8 % |
| 3 | 51 | 3.7 % | 3.2 % | 3.2 % |
| 4~6 | 98 | 3.1 % | 1.7 % | 1.7 % |
| 8과 12 | 64 | 0.7 % | 0.2 % | 0.2 % |

322개 중 10개가 5 % 넘게 틀렸고, 모두 요소가 하나나 둘입니다. 말없이 그만큼 틀린 문서가 5 %를 넘으면 경고를 만들기로 했는데 3.1 %여서 만들지 않았습니다. **다리마다 길이 방향
요소를 4개 이상, 최고 온도가 중요하면 8개 쓰십시오.** 옆면 냉각과 접촉, 과도 풀이는 이 측정에 없습니다.

## 거부

코드와 경로, 이름을 붙여 거부합니다. 메시를 만들기 전: 지정 전위 없음, 한 면에 전위와 전류, 한 면을 자기 자신과 잇거나 지정 전위
둘을 잇거나 전류 단자에 붙인 저항, 지정 온도도 대류도 없는 정상 문서, 빠진 물성, 모르는 경계나 영역 이름, 한 경계에 접촉 둘, study 시각이 아닌 계단 시각.
메시를 만든 뒤 풀기 전: 전위가 없는 떨어진 물체, 맞닿은 단자, 맞닿은 면이 없는 두 영역의 접촉, 표 밖의 지정 온도, 4,000,000개를 넘는 구간 값(구간 × 절점, 이런
배열 여섯 개가 0.2 GB).

풀이 중: 표를 벗어난 온도, 그리고 해를 찾지 못하면 `E-LOOP-DIVERGED`. 전류가 너무 크면 정상해가 없습니다(열 폭주). 이때 거부는
전류나 전압을 낮추라고 말하고, 과도에서는 구간을 밝힙니다. `iteration_limit`에서 멈춘 경우에는 그것이 해가 없다는 증명은
아니라고 말합니다.

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

`tests/simcase/test_thermoelectric3d_documents.py`와 `tests/simcase/test_split_regions.py`. 문턱은 종류를 쓰기 전에 등록했습니다. K3의 닫힌 해는 엔진이 이미 맞춘 것이므로, K3는
물리를 새로 확인하는 것이 아니라 문서 경로(단위, 이름, 키)와 메시 생성기가 만든 불규칙 메시에서의 오차를 봅니다. 물리는
[엔진에서](../galerkin/thermoelectric3d.md#검증) 확인했고, 넘지 못한 문턱의 목록도 그 문서에 있습니다.

| 기준 | 확인 | 문턱 | 측정 |
|---|---|---|---|
| K1 | 문서 = 같은 메시에서 엔진을 직접 부른 것: 전류, 표와 두 재료가 있는 저항, 대류와 열유속이 있는 전압, 계단 전류의 과도, 정상과 과도의 접촉 | 비트까지 같음 | 같음 |
| K2 | 문제 다섯을 SI와 mm, mA, mV, µV/K, °C, S/cm, S/cm², mΩ, ms로. 단위 있는 모든 자리를 두 단위로 적음 | T 1e-12, V와 열량 1e-10, 상대 | 충족 |
| K3a | 다리의 최대 냉각 229.669 K, 요소 0.05 mm | 찬 면 평균 0.05 K, 절점 최대 0.3 K | 1.1e-5 K, 0.0097 K |
| K3b | 접합의 펠티에 열, ±0.3 A, 0.05 mm | 접합 평균 0.05 K, 절점 0.3 K, 열량 1e-3 | 1.4e-7 K, 0.0018 K, 4.3e-7 |
| K3c | 두 재료 사이의 접촉, ±0.3 A와 양끝 40 K 차의 0 A, 0.05 mm: 닫힌 해 | 양쪽 평균 0.05 K, 열량과 전압 1e-3 | 4.8e-9 K, 5.2e-10(절점 최대 오차 0.0065 K) |
| K3d | 부하를 맞춘 발전: 0.2 A, 4 mW, 효율 1/12 | 1e-3 | 충족 |
| K3e | 톰슨 계수 일정, S(T)를 2 K 간격의 표로 | 절점 0.3 K | 0.028 K |
| K3f | 가장 좋은 정상 전류의 2.5배 펄스, 최저 214.212 K, 0.05 mm, 펄스 안 400걸음 | 0.5 K | 214.275 K |
| K4 | 위의 거부: 코드, 경로, 문구 | 전부 | 충족 |
| K5 | 풀이마다 에너지 수지 | 1e-10 | 충족 |
| K6 | 선형대수 라이브러리의 두 프로세서 커널(AVX-512, AVX2) | T 상대 1e-9 | 2.2e-16 |
| K7 | 두 프로세스 | 같은 요약 | 같음 |
| K8 | 기존 예제 문서 90개를 이 변경 전후로 | 시간 기록을 뺀 배열과 요약이 같음 | 같음 |
| K9 | 접촉의 절점 나누기: 부피, 넓이, 태그, 셋째 영역의 결합이 그대로 | 정확히 | 충족 |
| K9 | 1e12 S/m², 1e9 W/(m² K)인 접촉과 결합된 해의 차 | 1e-3 K | 7.5e-4 K |

예제도 확인합니다. 열전쌍은 구리를 뺀 두 다리의 교과서 식(0.129 W에 대해 0.1279 W), 발전 소자는 같은 식의 1차원 SciPy 풀이(전류와
열량 1e-3 이내), 펄스는 정상 출발점의 닫힌 해, 접촉은 열 수지 셋(0.02 K 이내)과 비교합니다.

일부러 넣은 다음 결함은 하나하나 시험을 실패하게 합니다: 전류의 부호, 저항의 단위, µV/K를 V/K로 읽기, 섭씨를 K로 읽기, 열량의
부호, 계단 전류를 한 구간 늦게 읽기, 접촉의 두 전도도 바꿔 쓰기.

## 한계

- P1 요소만 씁니다. 기울기는 요소 안에서 일정하므로, 뜨거운 점을 믿기 전에 메시를 줄여 비교하십시오.
- 저항 하나, 계단 모양의 전류 이력만, 상수 열용량이며, 부피 열원과 복사는 없습니다.
- 접촉은 경계 전체를 덮고, 전도도는 상수이며, 접촉 자체의 제베크 계수는 없습니다.
- 물성은 등방이고 온도에만 의존합니다.
- 거친 메시는 정상 상태가 없는 전류에도 답을 줄 수 있으며, `W-THERMAL-RUNAWAY`가 [이를 알립니다](#정상-상태가-없는-경우).
- 변이나 점으로만 닿은 도체가 흘려 보내는 전류는 온도 차가 흘리는 것도 메시에 따라 다릅니다. `W-CONTACT-WITHOUT-AREA`가
  [알리며](electric_steady3d.md#변이나-점으로만-닿은-도체), 과도에서는 한 번만 알립니다. `physics.<n>.accept`로 확인한 것으로
  표시합니다. `contact`를 둔 경계에서는 찾지 않습니다.
- 수렴한 상태는 해 하나입니다. 최대 전류 근처에는 더 뜨거운 두 번째 해가 있을 수 있고, `initial_temperature`가 어느 쪽을 찾을지
  정합니다.
- physmat에는 제베크 계수와 열전 재료가 없습니다. 출처가 있는 값을 직접 주십시오.
