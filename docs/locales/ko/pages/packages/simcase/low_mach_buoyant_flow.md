# 온도 차이가 큰 기체의 자연 대류(`thermal.low_mach_buoyant2d`)

[English](../../../../../packages/simcase/low_mach_buoyant_flow.md) | **한국어**

[문서 홈](../../index.md)

`thermal.low_mach_buoyant2d`는 닫힌 영역 안 이상기체의 정상 층류 자연 대류를, 둘레 고체의 열전도와 함께 풉니다. 밀도는 모든 점에서
rho = P / (R T)이므로 온도가 수백 켈빈 차이 나도 됩니다. [`thermal.buoyant2d`](buoyant_flow.md)(Boussinesq)가
`W-NON-BOUSSINESQ`로 경고하는 범위입니다. P는 열역학적 압력으로, 절대 압력이고 닫힌 부분마다 균일하며 그 안에 밀봉된 기체의 질량으로
정해집니다. 그래서 밀봉된 틈의 압력이 얼마까지 오르는지도 이 해석이 알려 줍니다. 엔진은
[`galerkin.low_mach_buoyant_flow`](../galerkin/low_mach_buoyant_flow.md)이고, 형상, 메시, 벽, 열 키, 고체는 `thermal.buoyant2d`와 같습니다.

어느 종류를 쓸지: 기체 온도가 상온 부근 기준 온도에서 약 30 K 안에 머물면 `thermal.buoyant2d`를 씁니다. 액체와 열린 경계도 받습니다. 그보다
크게 벗어나는 닫힌 공간의 기체에는 이 종류를 씁니다.

[`examples/simcase/low_mach_hot_wall_gap.json`](../../../../../../examples/simcase/low_mach_hot_wall_gap.json): 20 °C, 1 atm에서 밀봉한
공기가 폭 20 mm, 높이 40 mm의 틈에 있습니다. 한쪽은 500 K 벽, 다른 쪽은 바깥면이 300 K인 두께 3 mm 유리판입니다. 기체는 절대 압력
137 kPa에 이르고 깊이 1 m당 52 W를 나릅니다. 약 20초.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/low_mach_hot_wall_gap.json"))
part = result.summary()["gas_parts"][0]
part["thermodynamic_pressure"]           # {"value": 136850.5, "unit": "Pa"}: 절대 압력
part["pressure_change_from_fill"]        # {"value": 35525.5, "unit": "Pa"}: 바깥이 채움 압력일 때 압력계가 보일 값
part["radiation_left_out"]               # 이 해석이 뺀 열의 크기(아래 참고)
```

## 키

`materials.<m>`: `dynamic_viscosity`를 주는 재료가 기체입니다. 나머지는 고체이며 상수 `thermal_conductivity`가 하나 필요합니다. 기체가 줄 것:

| 키 | 뜻 |
|---|---|
| `dynamic_viscosity` | 값 하나, physmat 표(`"physmat:dry_air_vs_temperature"`), 또는 Sutherland 법칙(아래). 표와 법칙은 기준 온도가 아니라 점마다 푼 온도에서 평가합니다 |
| `specific_gas_constant` | 킬로그램당 기체 상수 R, J/(kg K): 공기 287, 헬륨 2077 |
| `specific_heat_capacity` | 상수 c_p 하나. 어떤 이상기체도 함께 가질 수 없는 c_p와 R(c_p / (c_p − R)이 5/3 초과)은 거부합니다(`E-DOMAIN`). 대개 몰당 기체 상수를 쓴 경우입니다 |
| `prandtl_number` | k = mu c_p / Pr, 점성을 따라 바뀜. 공기 0.71. 이것을 주거나 |
| `thermal_conductivity` | 상수 값 하나를 줌 |

기체의 `mass_density`, `volumetric_heat_capacity`, `isobaric_expansion_coefficient`는 이름으로 거부합니다. 이상기체가 정하는 값입니다.

```json
"dynamic_viscosity": {"model": "sutherland", "reference_value": "1.68e-5 Pa s", "reference_temperature": "273 K",
                      "sutherland_temperature": "110.5 K", "temperature_range": ["200 K", "1000 K"]}
```

mu(T) = mu_0 (T/T_0)^(3/2) (T_0 + S)/(T + S). 표와 법칙은 밖으로 늘이지 않습니다. 범위 밖의 지정 온도는 거부합니다(`E-OUTSIDE-VALID`).

`physics.<n>`:

| 키 | 뜻 |
|---|---|
| `type` | `thermal.low_mach_buoyant2d` |
| `fill_absolute_pressure`, `fill_temperature` | 기체를 밀봉한 상태, 예: `"1 atm"`과 `"20 degC"`. 밀봉된 공간에는 둘 다 필요하며 가정하는 값은 없습니다. 닫힌 부분은 모두 이 상태로 채워집니다 |
| `thermodynamic_pressure`, `reference_temperature` | 작은 구멍으로 통기되는 공간에서 채움 상태 대신 씀: 압력을 주면 질량이 따라 정해집니다 |
| `gravitational_acceleration` | 필수: m/s²의 `[x, y]` |
| `flow.prescribed_velocity` | 기체의 바깥 경계마다 `{경계: [0, 0] m/s}`. 덮개는 자기 면을 따라 움직일 수 있습니다. 경계를 뚫는 속도는 거부합니다 |
| `flow.body_force_density`, `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | `thermal.buoyant2d`와 같음 |
| `stabilization`, `load_step_count`, `iteration_limit` | `thermal.buoyant2d`와 같음 |

`flow.traction`은 거부합니다. 여기서는 기체의 모든 부분이 닫혀 있습니다.

압력은 절대 압력입니다. 실수로 게이지 압력을 쓰면 기체의 질량이 틀립니다. `"1.2 bar"` 자리에 `"0.2 bar"`를 쓰면 `W-MAGNITUDE`가
나오지만(50에서 150 kPa 밖), 절대 압력 2 bar인 게이지 `"1 bar"`에는 아무것도 나오지 않습니다. 실제로 그 범위 밖인 채움 압력은
`{"value": "70 bar", "accept": {"W-MAGNITUDE": "헬륨 용기"}}`처럼 씁니다.

## 결과

배열은 `thermal.buoyant2d`의 것에 속도 점의 `mass_density`(kg/m³)를 더한 것입니다. 장 `pressure`는 부분마다 평균이 0인 유체역학적 압력입니다. 몇
파스칼에 그치며 상자 벽이 받는 압력이 아닙니다. 요약에는 열 유량, 온도, 에너지 수지, Rayleigh 수 외에 다음이 있습니다.

- `gas_parts`, 닫힌 부분마다 하나: `thermodynamic_pressure`(절대), `pressure_change_from_fill`, `mass_per_depth`와 `fill_mass_per_depth`,
  가장 작은 밀도와 큰 밀도, `maximum_mach_number`, `hydrostatic_pressure_ratio`, `radiation_left_out`
- 푼 온도에서의 `dynamic_viscosity_range`와 `thermal_conductivity_range`
- `rayleigh_number`: 중력 방향 높이와 온도 범위로 얻은 엔진의 추정

Nusselt 수는 없습니다. 전도율이 틈을 가로질러 바뀌면 기준 상태가 필요하고, 그 선택은 사용자의 몫입니다.

<a id="radiation"></a>**복사는 결과에 없으며, 이런 온도에서는 기체가 나르는 열보다 클 때가 많습니다.** 기체에 온도 차이가 있으면 늘 알리고
(`I-RADIATION-LEFT-OUT`), 부분마다 숫자 셋을 줍니다.

- `black_wall_heat_flux`: 벽의 최고·최저 온도에서 sigma (T_hot⁴ − T_cold⁴). 400과 300 K 사이에서 992 W/m²이며, 10 mm 틈의 전도는 약
  260 W/m²입니다
- `largest_heat_rate_per_depth`: 그 부분의 모든 벽에 대한 sigma (T⁴ − T_cold⁴)의 적분. 투명한 기체를 지나는 어떤 복사 교환도 이보다 많이
  나르지 못합니다
- `heat_rate_taken_from_walls_per_depth`: 이 해에서 기체가 벽에서 받는 열

방사율이 낮은 벽(광택 금속, 코팅 유리)이면 복사가 작습니다. 이 종류는 복사를 연성하지 않습니다.

## 진단과 오류

| 코드 | 언제 |
|---|---|
| `W-LOW-MACH-HEAT-BALANCE` | 경계를 지나는 열이 가장 큰 열 항의 1e-3보다 많이 어긋남: 메시가 너무 거칠고, 압력에도 그만한 오차가 있음 |
| `W-LOW-MACH-GAS-DENSITY` | 채움 상태의 P / (R T)가 0.01에서 100 kg/m³ 밖: 압력과 기체 상수의 단위, 또는 유체가 기체인지 확인하세요 |
| `W-LOW-MACH-RANGE` | 한 부분의 (T_hot − T_cold) / (T_hot + T_cold)가 0.6 초과. 발표된 해와 비교한 가장 큰 값입니다 |
| `W-LOW-MACH-HYDROSTATIC` | 한 부분의 높이에 걸쳐 기체의 무게가 압력을 1 %보다 많이 바꿈(상온 공기로 약 85 m) |
| `W-LOW-MACH-SPEED` | 가장 큰 마하수가 0.1 초과 |
| `W-TEMPERATURE-OUTSIDE-DATA` | 기체나 고체가 모든 지정·주변 온도보다 그 범위의 1 % 넘게 뜨겁거나 차가운데 그럴 열원이 없음: 메시가 얇은 층을 풀지 못함. 그래도 열 균형은 맞을 수 있음(500 K와 300 K 사이 40 mm 정사각형을 `element_size` 12 mm, `stabilization` `none`으로 풀면 287 K인 점이 생김) |
| `I-LIBRARY-TEMPERATURE` | 라이브러리 고체의 상수 열전도율이, 풀이에서 그 고체가 가진 어떤 온도와 1 K 넘게 다른 온도의 값임. 문구가 두 온도를 알림 |
| `I-RADIATION-LEFT-OUT` | 온도가 다른 벽 사이의 [복사](#radiation)가 결과에 없음 |
| `W-TURBULENCE-LIKELY`, `W-REST-ABOVE-ONSET`, `W-ROUNDING-RESOLUTION`, `W-CONVECTION-CORNER`, `W-BUOYANT-ENGINE`, `I-CONTINUATION`, `E-CONTINUATION-STOPPED` | [`thermal.buoyant2d`](buoyant_flow.md#진단과-오류)와 같음 |

여기서는 `I-CONTINUATION`이 흔합니다. 온도 차이가 크면 Newton 방법에 중력 단계가 필요할 때가 많습니다. 결과의 결함이 아닙니다.

## 한계

정상, 층류, 평면 2D, 닫힌 부분. 복사, 열린 경계, 시간 변화, 온도에 따라 바뀌는 비열과 고체 전도율은 없습니다. 공기의 비열은 300에서 800 K
사이에 약 9 % 커지므로 평균 온도 부근의 값을 쓰십시오.

## 검증

| 경우 | 기준 | 결과 |
|---|---|---|
| 같은 메시에서 문서와 엔진: 고체 옆의 기체, 유리판을 사이에 둔 두 부분 | 비트까지 같은 장 | 같음: 속도, 압력, 온도, 밀도, P, 질량 |
| 발표된 공동, Ra 1e6, (T_hot − T_cold)/(T_hot + T_cold) = 0.6, Sutherland 점성(Le Quéré 외 2005, ESAIM: M2AN 39(3), 609–616, T2) | Nu 8.6866, P/P_0 0.924487 | 두 벽의 Nu 1e-4 이내, P/P_0 4e-5 이내. 삼각형 12,936개(두 벽에서 L/200, 가장 큰 요소 L/40), 느린 테스트로 12분 |
| 정사각 공동, Ra 1e4, 온도 비 0.005, 같은 메시의 `thermal.buoyant2d`와 비교 | Nu 1e-4 이내, 속도 1 % 이내 | 6e-6과 0.24 % |
| 무중력, 10 mm 틈, 400과 300 K | P = P_fill (T_h − T_c) / (T_fill ln(T_h/T_c)), 질량 | 1e-6 이내, 1e-12 이내 |
| 무중력, 두 틈과 2 mm 판 | 직렬 저항 셋의 벽 온도, 틈마다의 압력 | 1e-6 이내 |
| 헬륨 공동, Ra 1e6, 1523과 773 K, 7 MPa, Pr 0.71, 다른 코드와 비교(Martineau 외 2009, INL/EXT-09-15333, 표 6과 7). 한 번 돌렸고 테스트에는 없음 | 상수 물성: Nu 8.788, P/P_0 0.9620. Sutherland: 8.725, 0.9751 | Nu +0.56 %와 +0.82 %, P/P_0 −0.15 %와 +0.13 % |
| 밀봉 해석의 압력으로 통기 | 밀봉 해석의 장 | 1e-9 이내 |

헬륨 줄은 비교이지 기준값이 아닙니다. 보고서는 Prandtl 수를 밝히지 않는데, 그 Boussinesq 값은 0.71이 아니라 2/3에 맞고, 2/3에서 Nu의 차이는
0.17 %와 0.43 %입니다. 나머지는 보고서의 보존형 값에 있으며, 이 값은 저마하 모델이 아니라 압축성 모델로 푼 것입니다. 발표된 공기 공동에서는
밀도 변화를 넣은 값이 Boussinesq 값보다 큰데 보고서의 헬륨에서는 작습니다.

Boussinesq 종류가 얼마나 벗어나는지, 셋째 경우를 더 큰 온도 차이로 풀면(상수 점성과 전도율, Ra 1e4, 같은 평균 온도와 채움): 온도 비 0.2에서 열 유량은 0.04 %, 속도는 최대 9 % 다릅니다.
0.6에서는 0.2 %와 최대 33 %이고, P가 채움 압력의 0.844배로 떨어지는데 Boussinesq 종류는 이 값을 줄 수 없습니다. 따라서 차이는 공동 전체의 열
유량이 아니라 속도, 국소 값, 압력에서 드러납니다. 점성과 전도율이 온도를 따라 바뀌면 열 유량도 달라지며, 이 비교에는 그것이 없습니다.

테스트는 `tests/simcase/test_low_mach_buoyant_documents.py`에 있고, 메시 수렴을 포함한 엔진 자체의 검증은
[엔진 문서](../galerkin/low_mach_buoyant_flow.md#검증)에 있습니다.
