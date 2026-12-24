# 윤활 접촉 문서(`mechanics.elastohydrodynamic_contact`)

[English](../../../../../packages/simcase/elastohydrodynamic_contact.md) | **한국어**

볼과 궤도 사이, 또는 롤러 밑의 유막은 얼마나 두껍고, 표면 거칠기보다 두꺼울까요? 이 문서는 설계자가 아는 값으로 답합니다. 두 물체의 반지름,
하중, 표면 속도, 그리고 어떤 온도의 기름입니다. 해석기는 [`galerkin.elastohydrodynamic`](../galerkin/elastohydrodynamic_point.md)이며 정상 상태,
한 온도, 매끄러운 표면을 가정합니다. Python과 명령줄에서 실행하고, Studio 페이지와 그림은 없습니다.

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
`ehl_roller_on_flat`은 선접촉입니다. 기름 값은 예시용이며 제품 자료가 아닙니다.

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
| `inlet_length` | 접촉 앞쪽으로 기름이 틈을 채운 길이. 기름이 충분하면 생략 |
| `node_count` | 방향별 절점 수. 기본은 점접촉 129(홀수), 선접촉 800 |

문서 하나는 작동점 하나입니다. 온도나 하중을 바꿔 가며 보려면 Python에서 여러 문서를 실행하거나 `simcase optimize`, `simcase uncertainty`를 쓰십시오.

## 결과

요약에는 가장 얇은 막과 가운데 막(`smallest_gap`, `central_gap`), 가장 큰 압력과 Hertz 압력, 그 온도의 점성과 밀도, 환산 반지름, Moes 변수 M과 L, 물체별 마찰력과 마찰 계수,
평균 속력에 대한 미끄럼, 경고의 근거가 된 수가 있습니다. `fields.npz`에는 격자 위의 압력, 틈, 유막 비율이 있습니다.

`smallest_film_parameter`는 *가장 얇은* 막을 합성 거칠기 `sqrt(s1² + s2²)`로 나눈 값이며, 두 거칠기를 모두 주면 나옵니다. 가운데 막을 나누는
편람도 있는데 그 값은 더 큽니다.

## 마찰과 열

여기서 기름은 온도가 하나이고 전단을 받아도 묽어지거나 항복하지 않습니다. 실제 기름은 셋 다 일어납니다.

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
| `W-EHL-FRICTION` | 두 표면의 미끄럼이 평균 속도의 1 %를 넘거나, 막이 하중의 0.1을 넘는 전단을 받게 됨. 마찰이 실제 기름의 값이 아님. [마찰과 열](#마찰과-열) 참조 |
| `W-EHL-STARVED` | 준 `inlet_length`가 너무 짧거나 격자 밖의 기름이 하중을 나눠 받음 |
| `W-EHL-RANGE` | 틈의 기울기, 접촉 폭, 점성 법칙, 또는 1 nm 미만의 막이 [해석기의 범위](../galerkin/elastohydrodynamic_point.md#결과를-믿을-수-없는-경우) 밖임 |
| `W-EHL-GRID-EDGE` | 격자가 접촉 안에서 끝남 |
| `W-OIL-EXTRAPOLATED` | 온도가 제품 자료의 두 온도 밖임 |
| `I-EHL-SPIKE` | 압력 스파이크의 높이를 격자가 정함. 막은 거의 영향을 받지 않음 |

물리 항목의 `accept`로 인정하며, `--strict`는 경고를 셉니다.

## 한계

발열, 전단 유동화(결과에 주는 뜻은 [마찰과 열](#마찰과-열)), 기름 공급, 거친 표면의 해석, 변하는 하중은 없습니다. 문서는 접촉 하나를 알 뿐 베어링은 모릅니다. 하중을 가장 많이 받는 볼의 힘과 표면 속도는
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
격자를 잘라 냅니다. 일부러 넣은 결함 열다섯 가지는 저마다 한 기준 이상에서 걸립니다.

N3과 N6은 측정값과, 보고서의 표에서 읽은 입력을 함께 등록한 뒤에 해석기를 실행했습니다. 시험 온도 24 °C의 압력-점성 계수는 99 °C와 38 °C에서 직선으로 이어 구했고, 힘은 인쇄된 곡선에서 약 0.03 N(가장 작은 값의 12 %) 오차로 읽었습니다. 실행 전에 손으로 어림한 값으로 N3의 점 6개 중 5개는 충족할 것을 알았고, 1.19인 점만 열려 있었습니다. 검토자는 N6의 자료를 Hamrock–Dowson 식에 넣어 약 0.59, 0.56 µm를 얻었습니다. 시간을 줄이려고 K1, K5, K6과 K8의 한 줄을 더 작은 격자로 옮겼으며, 한계는 그대로입니다.

세 키는 등록 때와 다르게 씁니다. 마지막 것 말고는 내용이 같습니다.

| 등록 | 문서 |
|---|---|
| `viscosity_grade {at, kinematic_viscosity}`와 `mass_density {at, value}` | 한 기록 `data_sheet {temperature, kinematic_viscosity, mass_density, density_temperature, ...}` |
| `volumetric_thermal_expansion` | `isobaric_expansion_coefficient`(유체에 쓰는 레지스트리 이름) |
| 엔진처럼 수 하나나 둘인 `node_count` | 수 하나 |

출처: W. R. Jones, R. L. Johnson, W. O. Winer, D. M. Sanborn, *Pressure-viscosity measurements for several lubricants to 5.5×10⁸ N/m² and 149 °C*, NASA TN D-7736, 1974. L. D. Wedeven, *Traction and film thickness measurements under starved elastohydrodynamic conditions*, NASA TM X-71584, 1974(기름이 충분한 점). 0.1의 한계: S. Bair, W. O. Winer, NASA 과제 NSG-3106 최종 보고서, 1978: "traction in EHD contacts seldom exceeds one tenth of the average pressure".
