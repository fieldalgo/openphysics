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

요약에는 가장 얇은 막과 가운데 막(`smallest_gap`, `central_gap`), 가장 큰 압력과 Hertz 압력, 그 온도의 점성과 밀도, 환산 반지름, Moes 변수 M과 L, 물체별 마찰,
경고의 근거가 된 수가 있습니다. `fields.npz`에는 격자 위의 압력, 틈, 유막 비율이 있습니다.

`smallest_film_parameter`는 *가장 얇은* 막을 합성 거칠기 `sqrt(s1² + s2²)`로 나눈 값이며, 두 거칠기를 모두 주면 나옵니다. 가운데 막을 나누는
편람도 있는데 그 값은 더 큽니다.

## 진단

| 코드 | 언제 |
|---|---|
| `W-EHL-FILM-GRID` | 막의 추정 오차가 3 %를 넘거나 추정할 수 없음. `node_count`를 늘릴 것 |
| `W-EHL-ROUGHNESS` | 가장 얇은 막이 합성 거칠기의 3배 미만. 1배 미만이면 표면이 맞닿아 매끄러운 막으로는 설명할 수 없음 |
| `W-EHL-FRICTION` | 두 표면의 미끄럼이 평균 속도의 1 %를 넘음. 마찰은 뜨거워지지도 항복하지도 않는 기름의 값이라 지나치게 큼 |
| `W-EHL-STARVED` | 준 `inlet_length`가 너무 짧거나 격자 밖의 기름이 하중을 나눠 받음 |
| `W-EHL-RANGE` | 틈의 기울기, 접촉 폭, 점성 법칙, 또는 1 nm 미만의 막이 [해석기의 범위](../galerkin/elastohydrodynamic_point.md#결과를-믿을-수-없는-경우) 밖임 |
| `W-EHL-GRID-EDGE` | 격자가 접촉 안에서 끝남 |
| `W-OIL-EXTRAPOLATED` | 온도가 제품 자료의 두 온도 밖임 |
| `I-EHL-SPIKE` | 압력 스파이크의 높이를 격자가 정함. 막은 거의 영향을 받지 않음 |

물리 항목의 `accept`로 인정하며, `--strict`는 경고를 셉니다.

## 한계

발열, 전단 유동화, 기름 공급, 거친 표면의 해석, 변하는 하중은 없습니다. 문서는 접촉 하나를 알 뿐 베어링은 모릅니다. 하중을 가장 많이 받는 볼의 힘과 표면 속도는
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

K2의 300 °F는 준 온도보다 50 K 높으므로 두 온도 사이에서는 오차가 더 작을 것입니다(시험하지 않음). 벗어난 두 기름은 광유가 아닙니다. `W-EHL-GRID-EDGE`는 문서로는 나오지 않아, 시험에서는 해석기의
격자를 잘라 냅니다. 일부러 넣은 결함 아홉 가지는 저마다 한 기준 이상에서 걸립니다.

세 키는 등록 때와 다르게 씁니다. 마지막 것 말고는 내용이 같습니다.

| 등록 | 문서 |
|---|---|
| `viscosity_grade {at, kinematic_viscosity}`와 `mass_density {at, value}` | 한 기록 `data_sheet {temperature, kinematic_viscosity, mass_density, density_temperature, ...}` |
| `volumetric_thermal_expansion` | `isobaric_expansion_coefficient`(유체에 쓰는 레지스트리 이름) |
| 엔진처럼 수 하나나 둘인 `node_count` | 수 하나 |

출처: W. R. Jones, R. L. Johnson, W. O. Winer, D. M. Sanborn, *Pressure-viscosity measurements for several lubricants to 5.5×10⁸ N/m² and 149 °C*, NASA TN D-7736, 1974.
