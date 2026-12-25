# 윤활 접촉 문서(`mechanics.elastohydrodynamic_contact`)

[English](../../../../../packages/simcase/elastohydrodynamic_contact.md) | **한국어**

볼과 궤도 사이, 또는 롤러 밑의 유막은 얼마나 두껍고, 표면 거칠기보다 두꺼울까요? 이 문서는 설계자가 아는 값으로 답합니다. 두 물체의 반지름,
하중, 표면 속도, 그리고 어떤 온도의 기름입니다. 해석기는 [`galerkin.elastohydrodynamic`](../galerkin/elastohydrodynamic_point.md)이며 정상 상태와
매끄러운 표면을 가정합니다. 선접촉은 [막의 열](#열)도 함께 풉니다. Python과 명령줄에서 실행하고, Studio 페이지와 그림은 없습니다.

```json
{
  "openphysics": "0.3",
  "name": "Oil film between a ball and the inner race of a deep groove bearing",
  "geometry": {"contact": {"version": 1, "shape": "point", "bodies": {
    "ball": {"radius": ["6.35 mm", "6.35 mm"], "material": "steel", "rms_roughness": "0.02 um"},
    "race": {"radius": ["19.65 mm", "-6.6 mm"], "material": "steel", "rms_roughness": "0.05 um"}}}},
  "materials": {
    "steel": {"youngs_modulus": "207 GPa", "poisson_ratio": 0.3},
    "oil": {"data_sheet": {"temperature": ["40 degC", "100 degC"], "kinematic_viscosity": ["46 mm^2/s", "6.8 mm^2/s"],
                           "mass_density": "870 kg/m^3", "density_temperature": "15 degC",
                           "isobaric_expansion_coefficient": "7e-4 1/K"},
            "pressure_viscosity_coefficient": "2e-8 1/Pa"}},
  "physics": {"contact": {
    "type": "mechanics.elastohydrodynamic_contact", "lubricant": "oil", "temperature": "70 degC",
    "force": "200 N", "wall_velocity": {"ball": "5 m/s", "race": "5 m/s"}}}
}
```

`examples/simcase/ehl_ball_on_race.json`의 내용입니다. Hertz 압력 1.12 GPa에서 가장 얇은 막이 0.258 µm로, 합성 거칠기의 4.8배입니다.
`ehl_roller_on_flat`은 선접촉, `ehl_sliding_rollers`는 열을 넣은 선접촉입니다. 기름 값은 예시용이며 제품 자료가 아닙니다.

## 물체

`geometry.contact`에 두 물체의 이름을 씁니다. 메시는 만들지 않으며 `mesh` 블록은 거부합니다.

- `radius`는 접촉점의 곡률 반지름 `[운동 방향, 그 수직 방향]`입니다. **오목한 쪽은 음수, 평평한 쪽은 `"flat"`입니다.** 궤도에 놓인 볼을 떠올려
  보십시오. 구르는 방향으로 내륜은 볼 쪽으로 볼록한 원통이므로 19.65 mm입니다. 그 수직 방향으로 궤도는 볼을 감싸는 홈이므로 −6.6 mm입니다.
  홈은 볼보다 넓어야 합니다(6.35 mm에 대해 6.6 mm). 더 좁으면 한곳에서 닿지 않으므로 거부합니다.
- `shape` `"line"`은 롤러와 기어 이에 씁니다. 반지름은 하나씩이고 롤러 길이 `length`가 필요합니다.
- `material`은 `youngs_modulus`와 `poisson_ratio`를 줍니다. `rms_roughness`는 선택입니다.

## 기름

둘 중 한 가지로만 줍니다.

- **`data_sheet`**: 공급사 자료 그대로입니다. 두 `temperature`의 `kinematic_viscosity`(1 cSt = 1 mm²/s), `density_temperature`의 `mass_density`,
  그리고 `isobaric_expansion_coefficient`(광유는 약 6e-4~8e-4 1/K)입니다. 접촉 온도의 점성은 Walther 식 `log10 log10(v + 0.7) = A − B log10 T`로
  구합니다(v는 mm²/s, T는 K). 두 온도 밖이면 외삽이며 `W-OIL-EXTRAPOLATED`로 알립니다. 2 mm²/s보다 낮으면 식이 성립하지 않아 거부합니다.
- **`dynamic_viscosity`**: 접촉 온도의 점성 계수입니다. 동점성 계수도 요약에 넣으려면 `mass_density`를 함께 줍니다.

`pressure_viscosity_coefficient`는 접촉 온도의 값으로 언제나 필요합니다. 제품 자료에는 드물므로 공급사에 문의하십시오. 막 두께가 대략 이 값의
제곱근에 비례하므로 임의로 정하지 않습니다. NASA TN D-7736의 윤활제는 38 °C에서 1.4e-8~4.5e-8 1/Pa입니다.

## 물리 항목의 키

| 키 | 뜻 |
|---|---|
| `lubricant`, `temperature` | 기름의 재료 이름과 접촉 온도 |
| `force` | 두 물체를 누르는 전체 하중. 두 형상 모두 같음 |
| `wall_velocity` | *접촉점에 대한* 각 물체의 표면 속도. 같은 방향을 양수로 함. 구름 접촉에서는 두 값이 거의 같음 |
| `viscosity_law` | `"roelands"`(기본) 또는 `"barus"`. 뒤의 것은 수백 MPa를 넘으면 점성을 지나치게 크게 봄 |
| `compressibility` | `"dowson-higginson"`(기본) 또는 `"none"` |
| `heat` | `true`이면 막의 열을 함께 풂. 선접촉만 가능. [열](#열) 참조 |
| `inlet_length` | 접촉 앞쪽으로 기름이 틈을 채운 길이. 기름이 충분하면 생략 |
| `node_count` | 방향별 절점 수. 기본은 점접촉 129(홀수), 선접촉 800 |

문서 하나는 작동점 하나입니다. 온도나 하중을 바꿔 가며 보려면 Python에서 여러 문서를 실행하거나 `simcase optimize`, `simcase uncertainty`를 쓰십시오.

## 결과

요약에는 가장 얇은 막과 가운데 막(`smallest_gap`, `central_gap`), 가장 큰 압력과 Hertz 압력, 그 온도의 점성과 밀도, 환산 반지름, Moes 변수 M과 L, 물체별 마찰력과 마찰 계수,
평균 속력에 대한 미끄럼, 경고의 근거가 된 수가 있습니다. `fields.npz`에는 격자 위의 압력, 틈, 유막 비율이 있습니다.

`smallest_film_parameter`는 *가장 얇은* 막을 합성 거칠기 `sqrt(s1² + s2²)`로 나눈 값이며, 두 거칠기를 모두 주면 나옵니다. 가운데 막을 나누는
편람도 있는데 그 값은 더 큽니다.

## 열

`"heat": true`이면 선접촉에서 기름과 두 표면의 온도, 그리고 따뜻해진 기름의 막과 마찰도 나옵니다. **표면이 미끄러지거나 빠르게 구르면 언제나 쓰십시오.** 측정한 강철 원판과 비교하면 마찰은 열을 빼면 12~176배로 너무 크고, 넣으면 측정값의 0.8~2.0배였습니다. 9~28 m/s에서 막은
열을 빼면 1.3~3.5배, 넣으면 1.2~1.5배로 두꺼웠습니다([측정한 원판](#측정한-원판)). 열을 넣은 마찰은 측정값보다 크기도 하고 작기도 했으므로 설계에서 안전한 상한이나 하한으로 쓰지 마십시오. 접촉 하나는 5~20초, 진한 기름에 날카로운 압력 스파이크가 있으면 최대 3분 걸립니다. 수렴하지 않는 접촉은 그렇다고 알리기까지 7분이 걸리기도 합니다.

다음 자료가 필요하며 임의로 정하지 않습니다.

| 재료 | 자료 |
|---|---|
| 윤활제 | `thermal_conductivity`(광유는 약 0.13~0.15 W/(m K)), `specific_heat_capacity`(약 2000 J/(kg K)) |
| `data_sheet`가 없는 윤활제 | `mass_density`, `temperature_viscosity_coefficient`(−d ln µ/dT, 양수), `isobaric_expansion_coefficient`도. 모두 접촉 온도의 값 |
| 두 물체 | `thermal_conductivity`, `mass_density`, `specific_heat_capacity` |

제품 자료를 주면 점성의 기울기는 거기서 구합니다. `temperature`는 들어오는 기름과 접촉에서 먼 물체의 온도이며, 물체가 운전 중에 얼마나 따뜻해지는지는 직접 알아야 합니다. 접촉에 대해 멈춰 있는 표면은 식지 않으므로 거부합니다.
자료가 모두 있는데 `heat`를 정하지 않으면 `I-EHL-HEAT-UNUSED`가 알려 줍니다. 해가 안정되지 않으면 열을 어느 비율까지 넣고 풀었는지 알리는 오류로 끝납니다.

요약에는 `maximum_temperature_rise`와 `hottest_position`, 물체별 `maximum_surface_temperature_rise`, 그리고 `heat_rate`가 더해집니다. `heat_rate`는 `shear`와 `compression`이 만들고 `bodies`와 `oil`이 가져간 열입니다. `fields.npz`에는 (`column_position`, `layer_position`) 위의 `temperature_rise`, `velocity`,
`dynamic_viscosity`와 `surface_temperature_rise`가 더해집니다. 방법과 한계는 [해석기 문서](../galerkin/thermal_elastohydrodynamic.md)에 있습니다.

## 열을 뺀 마찰

`heat`가 없으면 기름은 온도가 하나이고 전단을 받아도 묽어지거나 항복하지 않습니다. 실제 기름은 셋 다 일어납니다.

- **`film_friction_force`는 대개 너무 크고, 높은 압력에서 미끄러지면 터무니없이 큽니다.** 측정한 접촉(아래 N3)과 비교하면 0.5 GPa에서 미끄럼 7, 18, 51 %일 때 1.2, 1.7, 3배, 1.2 GPa에서는 35~261배였습니다. `W-EHL-FRICTION`이 없을 때만, 그때도 조심해서 쓰십시오.
- `W-EHL-FRICTION`이 나오는 이유는 둘입니다. 두 면의 미끄럼이 평균 속력의 1 %를 넘거나, 막이 하중의 0.1을 넘는 전단을 받게 되는 경우입니다. 측정된 견인력은 이를 넘는 일이 드물고, 진한 기름은 여기서 미끄럼 1 % 미만에서도 넘습니다.
- 두 면이 맞닿으면 면끼리의 마찰이 더해집니다. 가장 얇은 막이 거칠기의 3배보다 얇으면 경고가 이를 알려 줍니다.
- **막은 실제보다 두껍게 추정됩니다.** 안전하지 않은 쪽입니다. 입구에서 생기는 열이 막을 얇게 하기 때문입니다. 미끄럼뿐 아니라 빠른 구름도 그렇습니다. 문서에는 열 자료가 없어 이를 알 수 없으므로 빠른 구름은 경고하지 않으며, 모든 요약이 `heat_note`로 이를 밝힙니다. 미끄럼이
  작으면 얇아진 막 때문에 실제 마찰이 이 값보다 클 수도 있습니다. 입력이 모두 있는 빠른 구름의 측정값을 찾지 못해, 이 경우를 시험한 것은 없습니다.

`film_friction_coefficient`는 막이 물체에 주는 힘을 하중으로 나눈 값이며, `wall_velocity`의 양의 방향이 양수입니다. 압력 기울기가 두 물체를 모두 밀기 때문에 두 물체의 값은 크기가 같고 부호만 반대인 관계가 아닙니다. 미끄럼은 두 속력의 차를 평균으로 나눈 값입니다.

## 진단

| 코드 | 언제 |
|---|---|
| `W-EHL-FILM-GRID` | 막의 추정 오차가 3 %를 넘거나 추정할 수 없음. `node_count`를 늘릴 것 |
| `W-EHL-ROUGHNESS` | 가장 얇은 막이 합성 거칠기의 3배 미만. 1배 미만이면 표면이 맞닿아 매끄러운 막으로는 설명할 수 없음 |
| `W-EHL-FRICTION` | 두 표면의 미끄럼이 평균 속도의 1 %를 넘거나, 막이 하중의 0.1을 넘는 전단을 받게 됨. 마찰이 실제 기름의 값이 아님. [마찰](#열을-뺀-마찰) 참조. `heat`를 켜도 기름은 묽어지거나 항복하지 않음 |
| `W-EHL-HEAT` | `heat`를 켰을 때: Péclet 수가 10 미만(느린 표면을 따라 열이 흐름), 온도 상승 100 K 초과, 또는 격자가 해상하지 못한 압력 스파이크의 최대 상승 |
| `W-EHL-STARVED` | 준 `inlet_length`가 너무 짧거나 격자 밖의 기름이 하중을 나눠 받음 |
| `W-EHL-RANGE` | 틈의 기울기, 접촉 폭, 점성 법칙, 또는 1 nm 미만의 막이 [해석기의 범위](../galerkin/elastohydrodynamic_point.md#결과를-믿을-수-없는-경우) 밖임 |
| `W-EHL-GRID-EDGE` | 격자가 접촉 안에서 끝남 |
| `W-OIL-EXTRAPOLATED` | 온도가, `heat`를 켰으면 가장 뜨거운 기름의 온도가, 제품 자료의 두 온도 밖임 |
| `I-EHL-HEAT-UNUSED` | 선접촉에 열 자료가 모두 있는데 `heat`를 정하지 않음 |
| `I-EHL-SPIKE` | 압력 스파이크의 높이를 격자가 정함. 막은 거의 영향을 받지 않음 |

물리 항목의 `accept`로 인정하며, `--strict`는 경고를 셉니다.

## 한계

전단 유동화, 점접촉의 열(결과에 주는 뜻은 [마찰](#열을-뺀-마찰)), 기름 공급, 거친 표면의 해석, 변하는 하중은 없습니다. 문서는 접촉 하나를 알 뿐 베어링은 모릅니다. 하중을 가장 많이 받는 볼의 힘과 표면 속도는
직접 구해야 합니다.

## 검증

실행 전에 등록한 기준입니다(`tests/simcase/test_elastohydrodynamic_contact.py`).

| 기준 | 비교 대상 | 한계 | 결과 |
|---|---|---|---|
| K1 | 손으로 만든 SI 값으로 엔진을 직접 부른 결과. 점접촉(원, 타원)과 선접촉 | 1e-12 | 충족 |
| K2 | 100, 210 °F에서 300 °F로 가는 Walther 식, NASA TN D-7736 표 I의 기름 13가지 | 11가지 이상에서 10 % | 꼭 11가지로 충족: 트랙션 유체 −13.8 %, 불소화 폴리에테르 +10.8 %, 나머지는 6.9 % 안 |
| K3 | 같은 기름과 온도의 밀도 | 1.5 % | 충족, 최대 0.8 % |
| K4 | 준 두 온도에서의 점성 계수 | 1e-9 | 충족 |
| K5 | 다른 단위로 쓴 같은 접촉 | 1e-12 | 충족 |
| K6 | 손으로 구한 환산 반지름, 물체 순서 바꿈, 운동 반대 | 1e-14, 1e-9 | 충족 |
| K7 | Hamrock과 Dowson의 9번 경우를 문서로, 절점 257개 | 엔진 값, 1e-9 | 충족 |
| K8, K9, K10 | 코드마다 한계의 양쪽, 거부, 저장, 40~100 °C에서 얇아지는 막 | 모두 | 충족 |
| N1, N1b | 미끄럼 1 %, 거칠기의 3배, 하중의 0.1 각각의 양쪽에서 `W-EHL-FRICTION`의 문구 | 정확히 | 충족 |
| N2 | 엔진의 힘과 비교한 마찰 계수, 물체 순서 바꿈 | 1e-12 | 충족 |
| N2b | 순수 구름에서 두 힘의 합과, 저장한 장에서 구한 −∫ h ∂p/∂x | 5 % | 충족: 선접촉 4.6 %, 점접촉 1e-9 미만 |
| N3 | 측정값보다 작지 않은 마찰, Wedeven, NASA TM X-71584의 점 6개 | 비 1 이상 | 충족: 0.50 GPa에서 1.19, 1.74, 3.0; 1.23 GPa에서 35, 73, 261 |
| N6 | 같은 보고서가 구름에서 측정한 가운데 막 0.592, 0.562 µm | 20 % | 충족: 0.557, 0.522 µm, 6 %와 7 % 얇음 |
| N4 | 현재 판으로 옮기기 전과 후의 두 예제 | 1e-9 | 같은 수 |

K2의 300 °F는 준 온도보다 50 K 높으므로 두 온도 사이에서는 오차가 더 작을 것입니다(시험하지 않음). 벗어난 두 기름은 광유가 아닙니다. `W-EHL-GRID-EDGE`는 문서로는 나오지 않아, 시험에서는 해석기의
격자를 잘라 냅니다.

`heat`를 켰을 때(`tests/simcase/test_elastohydrodynamic_contact_heat.py`):

| 기준 | 비교 대상 | 한계 | 결과 |
|---|---|---|---|
| H1 | 손으로 만든 SI 값으로 해석기를 직접 부른 결과, 기름의 두 형식 | 1e-12 | 충족, 모든 장 |
| H2 | 점성의 기울기와, 밀도 곱하기 점성의 차분. 기름 13가지, 38~99 °C | 1e-6 | 충족 |
| H3 | 99 °C의 기울기와 Roelands 법칙으로 구한 50 K 위의 점성과, 측정한 기름 13가지 | 9가지 이상에서 15 % | 12가지로 충족: 트랙션 유체 −15.7 %, 나머지는 8.4 % 안 |
| H4 | 기울기와 팽창이 0이면 열이 없는 접촉과 같음 | 1e-6 | 충족 |
| H5 | 다른 단위, 물체 순서 바꿈, 운동 반대 | 1e-12, 1e-9, 1e-9 | 충족 |
| H6 | 생긴 열과 나간 열, 저장한 장에서 구한 전단 열 | 1e-6, 3 % | 충족 |
| H7 | `heat`가 없는 문서 | 같은 수 | 충족 |
| H8 | 코드마다 한계의 양쪽, 거부, 저장 | 모두 | 충족 |

### 측정한 원판

T. A. Dow, J. W. Kannel, R. D. Stockwell(NASA CR-159428)은 지름 36 mm 강철 원판 둘(하나는 볼록함) 사이의 막과 견인력을 합성 파라핀계 기름으로 9~28 m/s, 0.75~1.4 GPa에서 측정했습니다. 문서는 운동 방향 반지름과 Hertz 압력이 같은 선접촉으로 풉니다. 기준은 이 접촉에 해석기를
실행하기 전에 등록하고 검토를 받았습니다.

| 기준 | 한계 | 결과 |
|---|---|---|
| M1, 열을 넣은 가장 얇은 막을 측정값으로 나눈 비. 구름, 1.0 GPa, 65와 90 °C, 속력 셋 | 여섯 모두 0.6~1.4 | **등록됨, 미충족**: 1.24, 1.52, 1.36; 1.17, 1.32, 1.25 |
| M2, 9에서 28 m/s까지 막이 두꺼워진 비를 측정한 비로 나눈 값. 압력 셋, 온도 둘 | 여섯 중 넷 이상에서 0.7~1.3, 열을 빼면 하나도 없음 | 충족: 0.93, 1.10, 0.75, 1.17, 1.07, 그리고 1.67; 열을 빼면 1.62~2.64 |
| M3, 열을 넣은 마찰의 미끄럼 부분, 점 8개, 미끄럼 3.5~12 % | 어디서도 측정값보다 작지 않음 | **등록됨, 미충족**: 90 °C에서 1.38~2.03배, 65 °C의 네 점에서는 해석기가 멈춤 |

**따라서 빠른 구름은 등록한 기준으로 확인되지 않았습니다.** 수가 보여 주는 것은 이렇습니다. 열을 빼면 가장 얇은 막은 측정값의 1.65, 2.91, 3.54배와 1.32, 1.83, 2.14배입니다. 속력에 따라 두 배 넘게 두꺼워지지만, 측정한 막은 0~33 % 두꺼워지고 90 °C, 1.4 GPa에서는 얇아집니다. 열을 넣으면
17~52 % 두껍습니다.

**등록한 계산 뒤에** 해석기를 바꿨습니다. 이제 적은 절점에서 시작하고, 필요하면 미끄럼을 마지막에 넣습니다. 여섯 막은 네 자리까지 그대로이고, 마찰 여덟 점이 모두 나왔습니다. 65 °C에서 1.20, 0.80, 1.33, 1.53배, 90 °C에서 1.65, 1.45, 2.03, 1.38배이며, 열을 빼면 12~176배입니다. 이 계산에서도 M3은
0.80 때문에 통과하지 못합니다. 등록한 규칙에 따라 열을 넣은 문서에서는 "대개 너무 크다"는 문구를 뺐습니다.

- **이것으로 가릴 수 없는 것:** 입구에 기름이 모자라거나 원판이 잰 온도보다 뜨거워도 막은 얇게 머뭅니다. 접촉은 길이가 폭의 약 여섯 배인 타원이었고, 발표된 식으로는 그 가운데 막이 선접촉의 0.87~0.91배이므로 M1의 비는 작아집니다. 막은 X선으로 쟀으며, X선은 가장 얇은 곳을 봅니다.
- **가정한 값:** 기름의 열전도율 0.15 W/(m K). 0.13과 0.17에서 막은 5 %까지 달라지고 M1과 M3의 판정은 그대로입니다.
- 마찰이 측정값에 가깝다고 해서 기름이 뉴턴 유체라는 뜻은 아닙니다. 실제 기름은 전단으로도 묽어지는 곳에서 여기서는 열이 기름을 묽게 합니다.

문서의 열에 일부러 넣은 결함 일곱 가지는 저마다 한 기준 이상에서 걸립니다. 나머지 코드에 넣은 결함 열다섯 가지는 저마다 한 기준 이상에서 걸립니다.

N3과 N6은 측정값과, 보고서의 표에서 읽은 입력을 함께 등록한 뒤에 해석기를 실행했습니다. 시험 온도 24 °C의 압력-점성 계수는 99 °C와 38 °C에서 직선으로 이어 구했고, 힘은 인쇄된 곡선에서 약 0.03 N(가장 작은 값의 12 %) 오차로 읽었습니다. 실행 전에 손으로 어림한 값으로 N3의 점 6개 중 5개는 충족할 것을 알았고, 1.19인 점만 열려 있었습니다. 검토자는 N6의 자료를 Hamrock–Dowson 식에 넣어 약 0.59, 0.56 µm를 얻었습니다. 시간을 줄이려고 K1, K5, K6과 K8의 한 줄을 더 작은 격자로 옮겼으며, 한계는 그대로입니다.

세 키는 등록 때와 다르게 씁니다. 마지막 것 말고는 내용이 같습니다.

| 등록 | 문서 |
|---|---|
| `viscosity_grade {at, kinematic_viscosity}`와 `mass_density {at, value}` | 한 기록 `data_sheet {temperature, kinematic_viscosity, mass_density, density_temperature, ...}` |
| `volumetric_thermal_expansion` | `isobaric_expansion_coefficient`(유체에 쓰는 레지스트리 이름) |
| 엔진처럼 수 하나나 둘인 `node_count` | 수 하나 |

출처: W. R. Jones, R. L. Johnson, W. O. Winer, D. M. Sanborn, *Pressure-viscosity measurements for several lubricants to 5.5×10⁸ N/m² and 149 °C*, NASA TN D-7736, 1974. L. D. Wedeven, *Traction and film thickness measurements under starved elastohydrodynamic conditions*, NASA TM X-71584, 1974(기름이 충분한 점). T. A. Dow, J. W. Kannel, R. D. Stockwell, NASA CR-159428(NTRS 19790006214), 표 1, 2, C-1. 0.1의 한계: S. Bair, W. O. Winer, NASA 과제 NSG-3106 최종 보고서, 1978: "traction in EHD contacts seldom exceeds one tenth of the average pressure".
