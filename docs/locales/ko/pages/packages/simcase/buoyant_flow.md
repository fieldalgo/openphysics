# 2D 문서의 자연 대류(`thermal.buoyant2d`)

[English](../../../../../packages/simcase/buoyant_flow.md) | **한국어**

[문서 홈](../../index.md)

`thermal.buoyant2d`는 정상 층류 자연 대류를 풉니다. 재료 영역의 유체는 자기 부력(Boussinesq)으로 움직이고 고체 영역은
열을 전도합니다. 유동과 온도는 한 계로 함께 풉니다. 엔진은 [`galerkin.buoyant_flow`](../galerkin/buoyant_flow.md)입니다:
유체 영역의 Taylor–Hood 유동, 모든 영역의 P2 온도, 중력 연속법을 쓰는 Newton 방법. 변을 공유하지 않는 유체 영역(유리판을
사이에 둔 두 공기층)은 따로 된 부분이며, 부분마다 압력 수준이 따로 있습니다.

한계는 엔진의 것입니다: 층류, 정상, Boussinesq(기준 온도에서 일정한 물성), 평면 2D. 그 이상을 요구하는 문서는 이름으로
거부합니다([키](#키) 참고).

예제 둘:

- [`examples/simcase/buoyant_cavity.json`](../../../../../../examples/simcase/buoyant_cavity.json): 50 mm 정사각 공기 공동.
  왼쪽 벽 298.15 K, 오른쪽 벽 288.15 K, 위아래 단열. 공기의 밀도, 점성, 비열은 기준 온도 293.15 K에서 physmat의 건조 공기
  표로 얻습니다. 폭 기준 Rayleigh 수는 약 1.3e5이고 Nusselt 수는 4.90입니다. 요소 4 mm, 몇 초.
- [`examples/simcase/buoyant_double_glazing.json`](../../../../../../examples/simcase/buoyant_double_glazing.json): 4 mm
  유리판(physmat의 용융 실리카) 양쪽의 20 mm 공기층 둘, 높이 100 mm, 실내 쪽 293.15 K, 실외 쪽 273.15 K. 공기층마다 약
  10 K가 걸려 폭 기준 Rayleigh 수가 1e4 가까이 되고, 유동이 공기층마다 열을 전도의 약 2.2배로 올립니다. 12 mm 공기층(약
  2e3)이면 거의 순수 전도입니다. 몇 초.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/buoyant_double_glazing.json"))
s = result.summary()
s["inward_heat_rate_per_depth"]          # {"left": {"value": 2.77, "unit": "W/m"}, "right": ...}
s["nusselt_number_by_part"]              # 공기층마다 Nusselt 수와 온도 차
s["fluid_parts"]                         # [{"regions": ["inner_gap"], "enclosed": true, ...}, ...]
s["continuation"]                        # Newton이 거친 중력 단계
```

## 키

형상은 `2d` 구성 요소 하나(평면, `depth` 있음)의 version 1 블록입니다. 영역과 경계 이름은 정상 열 종류와 같습니다.
유체–고체 경계는 종류가 스스로 더하는 미끄럼 없는 벽이며 이름이 `interface`입니다. 문서는 그 이름을 쓸 수 없습니다.

`materials.<m>`: `dynamic_viscosity`를 주는 재료는 유체이고, 나머지는 고체입니다. `isobaric_expansion_coefficient`는
있고 `dynamic_viscosity`가 없는 재료는 거부합니다(`E-PROPERTY-MISSING`): 점성을 빠뜨린 기체가 고체처럼 전도만 하게 되기
때문입니다. `mass_density`나 열용량을 주는 고체는 알립니다(`I-UNUSED-PROPERTY`): 정상 상태의 고체는 이를 읽지 않습니다.

- 고체에는 `thermal_conductivity`가 필요합니다. 국소 값이나 이름으로 부른 physmat 재료(`"physmat:fused_silica"`)를 쓸 수
  있습니다. 라이브러리의 상수 값은 physmat 자신의 온도에서의 값이며, 그 온도가 기준 온도와 1 K 넘게 다르면
  `I-LIBRARY-TEMPERATURE` 알림이 그렇다고 알립니다.
- 유체에는 `mass_density`, `dynamic_viscosity`, `thermal_conductivity`, `isobaric_expansion_coefficient`(일정 압력에서
  beta = −(1/rho) drho/dT)와, `volumetric_heat_capacity`(rho c_p) 또는 `specific_heat_capacity`(c_p, `mass_density`를
  곱함) 중 하나가 필요합니다. 표 규칙:
  - `mass_density`, `dynamic_viscosity`, `specific_heat_capacity`는 physmat 온도 표를 가리킬 수 있습니다
    (`"physmat:dry_air_vs_temperature"`, `"physmat:liquid_water_vs_temperature"`). 표는 기준 온도에서 평가하며, 점 사이는
    선형이고 밖으로 늘이지 않습니다. 기준 온도가 표 밖이면 표의 범위를 알리며 거부합니다(`E-OUTSIDE-VALID`).
  - 쓴 값과 그 값이 성립하는 온도는 모두 요약의 `material_values`에 있습니다.
- 팽창 계수는 늘 숫자입니다. physmat에는 유체의 팽창 계수가 없고, 1/T_ref를 가정하지 않습니다. 없으면 거부하며
  (`E-PROPERTY-MISSING`), 메시지가 문서의 기준 온도에서 이상 기체에 쓸 숫자를 알려 줍니다(예: 293.15 K에서
  0.00341122 1/K).
- 유체의 `linear_expansion_coefficient`와, 어떤 재료든 `volumetric_expansion_coefficient`(고체의 체적 팽창, 어떤 물리도 읽지
  않음)는 `isobaric_expansion_coefficient`를 알리며 거부합니다.

`physics.<n>`:

| 키 | 뜻 |
|---|---|
| `type` | `thermal.buoyant2d` |
| `reference_temperature` | 필수, 기본값 없음: 부력 rho beta (T − T_ref) g와 유체 물성의 T_ref |
| `gravitational_acceleration` | 필수, 기본값 없음: m/s²의 `[x, y]`, 예: `["0 m/s^2", "-9.80665 m/s^2"]` |
| `flow.prescribed_velocity` | `{경계: [x, y]}`; 벽은 `[0, 0] m/s`이고 입구는 [분포](flow2d.md#속도-분포)도 됩니다. 유체–고체 경계면이 아닌 유체의 모든 경계에는 여기의 벽이나 `flow.traction`의 열린 경계가 있어야 합니다; 고체로만 둘러싸인 유체(속이 빈 벽돌의 공동)는 빈 맵 `{}`을 받습니다; 둘 다 없는 경계는 이름을 알리며 거부하고(`E-KEY-MISSING`), 기본으로 열지 않습니다 |
| `flow.traction` | `{경계: [x, y]}`, 열린 경계(견인력 0이면 열림) |
| `flow.body_force_density` | N/m³의 `[x, y]`, 부력 외의 힘 |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | 정상 열 영역 문서와 같음 |
| `stabilization` | `"supg"`(기본값) 또는 `"none"` |
| `load_step_count` | 중력 단계의 최대 수(기본값 8: 먼저 전체 중력에서 Newton, 이어서 g/2^(n−1) … g) |
| `iteration_limit` | 중력 단계마다 Newton 반복 수(기본값 30) |

이름으로 거부(`E-CONTRACT`): `element_order`(온도는 P2), `flow.model`, `radiation`, `enclosure_radiation`,
`natural_convection`, `turbulence`, `initial_temperature`, 항목 안의 재료 키.

<a id="adjacent-walls"></a>온도가 다른 이웃한 벽(298.15 K의 `left`와 288.15 K의 `bottom`)은 거부합니다(`E-CONTRACT`,
"conflicting corner temperatures"): 모서리 점이 두 온도를 갖게 되기 때문입니다.

같은 메시 변에 붙은 두 이름(한 변과 그 일부 선택)은 둘을 알리며 거부합니다(`E-CONTRACT`): 두 속도, 또는 속도와 견인력; 두 온도;
온도가 고정된 변의 열유속이나 대류; 두 열유속이나 두 대류. 한 변의 열유속과 대류는 정상 열 문서처럼 더해집니다.

## 열린 경계와 기준 온도

견인력은 환산 압력입니다: `reference_temperature`에서의 정수압 rho g · x를 뺀 압력입니다. 그래서 열린 경계의 견인력은 바깥
유체가 `reference_temperature`에 있다고 말합니다. 한 유체 부분의 열린 변들이 g 방향으로 높이 dh에 걸쳐 있으면, 제 온도
T_in에 있는 바깥 유체의 정수압 차이 rho beta (T_ref − T_in) |g| dh가 그 사이에서 빠지고, 풀이에 아무 표시 없이 유동이
틀립니다. 높이가 다른 두 열림(수직 채널의 두 끝)에도, 수직 면의 열림 하나(수평 채널의 출구)에도 그렇습니다.

아래와 위가 견인력 0으로 열린 10 × 200 mm 공기 채널, 두 벽에 50 W/m², 아래로 293.15 K 공기가 들어옴, 일정 물성, 2 mm
요소:

| `reference_temperature` | 공기 유량 | 가장 뜨거운 공기 | 빠진 압력 |
|---|---|---|---|
| 293.15 K | 1.1864e-3 m²/s | 311.6 K | 0 |
| 303.15 K | 0.6104e-3 m²/s | 324.6 K | 0.0806 Pa |

교과서가 물성에 권하는 막 온도를 T_ref로 잡으면 여기서 유량이 절반이 됩니다.

**열린 채널의 규칙.** `reference_temperature`는 바깥 유체, 곧 들어오는 유체의 온도입니다. 물성은 막 온도에서의 숫자로
줍니다. physmat 표에서는 둘이 부딪힙니다: 표는 `reference_temperature`에서 읽으므로 한 키를 막 온도에서도 읽을 수는
없습니다. `mass_density`, `dynamic_viscosity`, `specific_heat_capacity`를 막 온도에서 표로 읽어 숫자로 쓰십시오.
`isobaric_expansion_coefficient`는 어차피 숫자입니다(이상 기체는 막 온도에서 1/T). 닫힌 공동은 영향이 없습니다: 거기서
T_ref는 압력만 바꿉니다.

**`W-OPEN-REFERENCE`.** 실행이 풀린 유동으로 판정하므로, 열림의 방향을 미리 알 필요가 없습니다:

- dh는 유체 부분의 모든 열린(견인력) 변의 가장 높은 점에서 가장 낮은 점을 뺀 g 방향 높이입니다. 수평 면에서 한 높이에 있는
  열린 변은 조용합니다(그때 T_ref는 압력만 옮김: 상자 윗면의 두 열림은 293.15 K와 298.15 K에서 반올림까지 같은 유량).
- 빠진 것은 바깥 유체의 무게이므로 T_in은 바깥 유체의 온도입니다. 이 순서로 잡습니다: 유체가 들어오는 열린 변의
  `prescribed_temperature`(유입량 가중); 없으면 방향과 상관없이 열린 변의 것(길이 가중: 아래가 바깥 온도를 말하는데 공기가
  열린 위로 떨어져 들어옴); 없으면 유체가 들어오는, 속도를 지정한 입구의 것(유입량 가중: 아래의 수평 채널); 없으면 풀이에서
  들어온 모든 유체의 온도이고, 메시지가 바꾼 뒤 다시 풀라고 알립니다. 열림이 293.15 K를 말하는 상자에 팬이 350 K 공기를
  불어 넣으면 293.15 K를 권합니다. 변의 유입이 경계 통과량 가운데 가장 큰 것의 1e-9를 넘으면 들어온다고 셉니다
  (`W-BACKFLOW-TEMPERATURE`의 규칙).
- 열림들이 말하는 온도가 풀린 범위의 1 %보다 크게 다르면(한쪽은 따뜻한 방, 다른 쪽은 찬 공기) 맞는 기준 온도가 하나도 없고
  평균은 어느 쪽에도 맞지 않습니다: 메시지가 그렇다고 알리고 `reference_temperature`를 권하지 않습니다. 모든 열림이 g에 대해
  평평하면, 열림마다 그 바깥 유체를 가장 높은 열림의 높이까지 제 온도로 보고 열림마다의 견인력을 줍니다.
- 빠진 압력이 그 부분의 풀린 온도 범위의 부력 rho beta (T_max − T_min) |g| dh의 1 %를 넘으면 경고합니다. 모든 열림이 g에
  대해 평평하면 문서의 견인력이 이미 열림 사이에 준 압력을 그것에서 뺍니다. 유체가 T_ref로 들어올 때의 견인력 차이는 일부러
  유동을 미는 것이므로 판정하지 않습니다.
- 메시지는 빠진 압력을 Pa로 주고 무엇을 쓸지 알립니다: `physics.<n>.reference_temperature`를 T_in으로(physmat 표를 읽는
  온도도 옮겨지므로 물성은 숫자로). 모든 열림이 곧고 g에 수직이면 다른 고침도 써서 줍니다: 낮은 열림마다의 견인력, 위
  채널에서는 `physics.<n>.flow.traction.<name>: ["0 Pa", "0.0805554535218 Pa"]`(바깥쪽 n으로 −p n). 높이가 있는 열림은
  그것을 따라 변하는 압력이 필요하고 견인력 값 하나로는 줄 수 없으므로, 거기서는 첫 고침만 권합니다. 실행이 압력을 더하는
  일은 없습니다.
- 문서에 팬의 압력이 있으면(열림 사이에 다른 견인력), 메시지는 기둥을 따로 알리고 그 옆에 문서 자신의 압력 차이를 주며, 견인력
  고침은 준 견인력에 기둥을 더한 값이라 팬이 남습니다: 5 W/m²로 식히고 두 끝에 293.15 K, T_ref 295.15 K, 아래에 ±0.002 Pa를
  준 짧은 채널은 어느 고침으로도 T_ref 293.15 K의 유량을 1e-10까지 냅니다(팬 대신 기둥을 쓰면 두 부호 모두 팬 없는 유량이
  나왔음). 견인력이 이미 기둥과 팬의 압력을 함께 담은 문서는 그대로 맞으며 경고를 받아들일 수 있습니다. 기둥을 다시 더하지
  마십시오: 실행은 둘을 가릴 수 없어 견인력 고침 뒤에도 같은 권고로 다시 경고하며, 그대로 따르면 기둥을 두 번 더하게 됩니다.
- 요약은 경고하든 않든 수를 남깁니다: `open_boundary_reference`.
- g에 대해 평평하지 않은 열림은 견인력이 담은 기둥을 인정받지 못하므로(높이가 있는 열림을 따라서는 견인력 값 하나로 담을 수
  없음), 그런 문서는 그래도 경고합니다.
- 잘못된 기준은 경고보다 먼저 풀이를 멈출 수 있습니다: 293.15 K의 낮은 옆 통풍구와 높은 옆 통풍구, 20 W/m²의 바닥을 가진
  60 × 100 mm 방은 5 mm 요소에서 T_ref 293.15 K로 풀리고 303.15 K에서는 0 g에서 멈춥니다. 열린 경계가 높이에 걸치고 지정
  온도가 있는 경계가 `reference_temperature`와 다른 온도를 말하면, `E-CONTINUATION-STOPPED`(시간에서는 `E-STEP-STOPPED`)는
  `physics.<n>.reference_temperature`에 있고 다른 권고보다 먼저 그것을 빠진 기둥과 함께 알립니다.
- 견인력 고침은 기준 고침이 풀리는 곳에서 멈출 수 있습니다: 위 채널을 50 mm 높이로 2.5 mm에서 303.15 K로 두고 기둥
  (0.0201 Pa)을 견인력으로 주면 시작하지 못하지만 T_ref 293.15 K는 풀립니다. 이어 풀기가 중력은 올리되 견인력은 올리지 않아
  g의 처음 비율들에서 견인력이 지나치게 큽니다. 기준 고침을 쓰십시오.

판정하지 않는 것: 아무것도 들어오지 않는 열림(출구뿐; 그 바깥 온도는 문서에 없음), 성층된 바깥 유체, 여러 온도로 들어오는
유체(평균을 권하며 기준 온도 하나로는 정확하지 않음).

## 진단과 오류

| 코드 | 언제 |
|---|---|
| `I-CONTINUATION` | Newton이 전체 중력에서 바로 수렴하지 않아 중력을 단계적으로 올림; 메시지가 단계(g의 비율, 반복, 잔차)를 나열 |
| `W-NON-BOUSSINESQ` | 유체에서 beta · max\|T − T_ref\|가 0.1을 넘음(엔진의 경고). 닫힌 벽 사이의 기체이면 메시지가 이상기체의 밀도로 푸는 [`thermal.low_mach_buoyant2d`](low_mach_buoyant_flow.md)를 알림 |
| `W-TURBULENCE-LIKELY` | 유체 영역의 Rayleigh 추정이 1e8을 넘음(엔진의 경고) |
| `W-REST-ABOVE-ONSET` | 아래에서 데운 유체 영역의 Rayleigh 추정이 임계값(1708) 위인데도 정지해 있음: Newton이 보통 불안정한 정지 상태를 찾음. 문서에는 초기 상태가 없어 어떤 문서 키로도 대류 상태에 이르지 못함(중력을 1% 기울여도 정지 상태); 메시지가 Python 경로를 알림: 소용돌이 하나 모양의 체적력으로 `galerkin.buoyant_flow.solve_buoyant_flow`를 풀고, 이어 `initial=` |
| `W-ROUNDING-RESOLUTION` | 온도 차이가 절대 수준 온도의 반올림보다 작음(300 K 벽 사이 대략 1e-7 K부터): 대류가 있든 없든 속도가 적어도 대략 eps T0 / dT만큼 틀릴 수 있음(옆에서 데운 공기 정사각형에서 잼; 벽 열유속이나 체적 열원이 있으면 더 큼); `prescribed_temperature`에서 |
| `W-BACKFLOW-TEMPERATURE` | 지정 온도가 없는 경계로 유체가 들어옴: 자연 조건이 주는 온도를 가져오며 `reference_temperature`가 아님. 유동 조건(견인력이나 지정 속도)을 준 이름의, 지정 온도가 덮지 않는 변에서 판정: 팬 입구나 두 열림을 둘러싼 형상의 옆변은 그 선택들로 판정 |
| `W-INLET-TEMPERATURE`, `W-INLET-CONDUCTION` | 고체 옆의 입구에서 유체가 적은 온도와 다르게 들어옴; 입구의 온도가, 함께 붙잡은 고체나 유체를 거슬러 열의 큰 몫을 전도로 옮김. 규칙, 한계, 해결은 [`thermal.conjugate2d`](conjugate_heat.md#입구)와 같습니다. 유체에만 있는 입구는 고체와 공유하는 점의 온도를 고정하지 않습니다. `physics.<n>.prescribed_temperature.<이름>`에 붙음 |
| `W-OPEN-REFERENCE` | 유체 부분의 열린 경계가 g 방향 높이에 걸쳐 있고 유체가 `reference_temperature`와 다른 온도로 들어옴: 그 사이의 바깥 유체 정수압 차이가 빠짐. 메시지가 그 값을 Pa로, 쓸 고침을 알림([열린 경계](#열린-경계와-기준-온도)); `physics.<n>.reference_temperature`에서 |
| `W-PRESCRIBED-FLOW` | 입구를 지나는 풀린 유량이 `prescribed_velocity`의 유량과 1 % 넘게 다름: 입구의 끝점이 벽이나 고체의 속도를 갖는데 요소가 너무 적어 메우지 못함(두 고체 사이의 덕트를 요소 하나가 가로지르면 3분의 1을 잃음); `mesh.element_size`를 줄이세요. 위치는 `physics.<n>.flow.prescribed_velocity.<이름>` |
| `W-ENERGY-BALANCE` | 상대 에너지 수지가 1e-2를 넘음: 너무 거친 메시 |
| `W-TEMPERATURE-OUTSIDE-DATA` | 열원이 허용하지 않는데 온도가 지정·주변 온도의 범위를 그 범위의 1 % 넘게 벗어남: 얇은 층을 풀지 못함(엔진의 경고) |
| `I-LIBRARY-TEMPERATURE` | physmat의 상수 값이 기준 온도와 1 K 넘게 다른 온도의 값 |
| `W-BUOYANT-ENGINE` | 첫 단어에 해당하는 코드가 없는 엔진의 그 밖의 경고: 내용은 메시지에 있고 `physics.<n>`에서 냄; 실행은 성공함 |
| `E-CONTINUATION-STOPPED` | 어떤 경로도 전체 중력에 닿지 못함. 메시지가 도달한 g의 가장 큰 비율, 마지막 잔차, 유체 부분이 여럿이면 잔차가 가장 큰 부분을 알림; 오류에 `fraction`, `residual`, `steps`가 있음. 엔진의 마지막 반복값에서 지정 온도가 없는 유체 경계로 유체가 들어오면(`W-BACKFLOW-TEMPERATURE`의 규칙), 메시지가 그 경계를 가능성 높은 원인으로 알리고 걸음이나 반복을 늘리는 대신 그곳의 `prescribed_temperature`나 흐름 반전을 권함(열린 위쪽으로 들어오도록 뒤집은 관통 유동은 멈추고, 위쪽에 300 K를 주면 풀림). 결과는 쓰지 않음 |

엔진의 경고는 첫 단어에 따라 저마다 코드 하나에 대응합니다. 첫 단어에 해당하는 코드가 없는 경고는 버리지 않고 엔진의 글과 함께 `W-BUOYANT-ENGINE`으로 냅니다.

## 결과

배열은 [`thermal.conjugate2d`](conjugate_heat.md)의 것(절점 좌표, 삼각형, 영역, 변을 포함한 P2 온도, 열유속, 셀 Peclet
수, 유동 부분 메시와 그 속도·압력)에 유동 절점마다 유체 부분을 주는 `flow_node_part`를 더한 것입니다.

요약에 있는 것:

- 경계마다 들어오는 열(`inward_heat_rate_per_depth`), `relative_energy_balance`, `temperature_agreement`;
- 유체가 경계마다 실어 나르는 열(`outward_enthalpy_flow_per_depth`, `thermal.conjugate2d`처럼 rho c_p T u·n의 적분),
  `volumetric_flow_rate_per_depth`, `prescribed_flow`(지정한 속도에 알짜 유량이 있는 이름마다 밖으로 나가는 유량의 `requested`와
  `actual`, [`flow.stokes2d`](flow2d.md)와 같음), `energy_balance`(열원, 전도로 들어온 열, 엔탈피 유출). 열린 경계가 있으면 들어오는 열의
  합이 0이 아니며, 그 차이는 유체와 함께 나갑니다. 위가 열린 공동에서 들어온 열 대비 들어온 열 − 나간 열은 12.5, 6.25,
  3.125 mm에서 7e-2, 7e-3, 1.4e-4입니다;
- 열린 변이 g 방향 높이에 걸치고 유체를 받아들이는 유체 부분마다 `open_boundary_reference`: 열린 경계, `entering_through`,
  `entering_temperature_from`(`source`: `opening_inflow`, `opening`, `inlet`, `solution`과 그 경계),
  `outside_temperatures`, `several_outside_temperatures`, `entering_temperature`, `height_difference`, `missing_pressure_difference`, `share_of_buoyancy`, `warned`,
  `traction_alternative`(견인력으로 줄 수 없으면 null), 곧 `W-OPEN-REFERENCE`의 수
- 유체 영역마다 `rayleigh_number`: 엔진의 추정 g beta dT L³ / (nu alpha). dT는 영역의 온도 범위, L은 g 방향의 크기입니다
  (g가 수직이면 높이이며 공기층의 폭이 아님);
- `nusselt_number_by_part`: g를 가로질러 뜨거운 지정 온도 벽과 찬 지정 온도 벽 사이에 직렬로 놓인 층에 대해, 높이 전체를
  차지하는 닫힌 부분마다 장치를 지나는 열을 그 부분을 가로지르는 전도 k ΔT H / w로 나눈 값입니다(e는 g를 가로지르는 방향,
  w는 e 방향의 폭, H는 g 방향의 높이, ΔT는 e 방향 두 옆면 사이). 그 배치일 때만 계산합니다: 뜨거운 벽과 찬 벽이 영역의
  g를 가로지르는 두 옆면이고 각 온도가 제 옆면 전체를 덮어야 하며, 모든 열이 뜨거운 벽에서 찬 벽으로 가야 합니다: 어디에도
  열원, 들어오는 열유속, 대류가 없고, 뜨거운 벽이 받는 열과 찬 벽이 내놓는 열이 서로 1 % 안이어야 합니다. 높이 전체의 층이
  아닌 부분, 열린 부분, 아래에서 데운 유체는 빼고, 열이 다른 곳으로 드나들면 모든 부분을 빼며, `nusselt_number_note`가
  이유를 알립니다;
- `fluid_parts`(영역, 유동 절점, 닫힘), `continuation`(시도한 모든 중력 단계), `material_values`;
- `pressure_note`. 닫힌 부분마다 압력은 그 부분에서 평균 0, 즉 저마다의 0이므로 닫힌 두 부분의 압력 수준은 비교할 수
  없습니다. 열린 경계가 있는 부분은 옮기지 않습니다. T_ref에서의 정수압 rho g · x는 들어 있지 않습니다.

벽이 모두 한 온도이거나 온도 차가 없는 유체 영역에는 유동이 없습니다. 그때 요약은 최대 속력 0(반올림 수준), 그 영역의
Rayleigh 추정 0을 보이고, Nusselt 수는 없습니다(열이 지나지 않음; `nusselt_number_note`가 알림).

## 검증

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

확인은 `tests/simcase/test_buoyant_flow_documents.py`에 있으며 코드보다 먼저 등록했습니다(2026-12-23, 같은 날 보정 둘).
Linux에서 2026-12-23에 측정했습니다.

| 확인 | 사례 | 기준 | 측정 |
|---|---|---|---|
| S1 | 공동 예제 대 실행의 메시에서 직접 부른 `solve_buoyant_flow`(입력은 테스트가 physmat에서 직접 얻음) | u, p, T와 연속법 기록이 비트 단위로 같음 | 같음(SUPG; 안정화 없음은 느린 묶음) |
| S2 | SI 단위 공동 대 같은 Ra(1.31e5)와 Pr의 엔진 무차원 공동, 실행의 메시를 1/L로 축소 | 축척한 u, T와 압력 자체가 범위의 1e-9 이하 | u 4.6e-15, p 3.0e-14, T 9.0e-15 |
| S3 | physmat에서 얻은 값 | T_ref에서 physmat 자신의 표와 1e-15까지 같음; 표 밖이면 거부; 상수는 physmat의 값과 같음; 다른 종류는 이 물성의 표를 여전히 거부 | 요구대로 |
| S4 | 이름으로 거부: T_ref, 중력, beta 없음; physmat의 beta; 유체의 선팽창; `element_order`, `flow.model`, 복사, 난류; `load_step_count` 0; 한 점에서 닿는 유체 부분 | 코드마다 그 경로에서; beta 메시지가 이상 기체 숫자를 알림 | 요구대로 |
| S5 | 코드: 공동 중력의 10배(연속법이 필요); beta dT 0.25; Rayleigh 추정 2e8인 안정 성층(16 × 16); `load_step_count` 1, `iteration_limit` 2 | 엔진이 경고하거나 멈추는 곳에서만 코드 | 요구대로; 멈춘 실행은 비율 0을 알림 |
| S6 | 이중 유리 | 닫힌 부분 둘; 실행의 수지 안에서 뜨거운 쪽 = 찬 쪽; 부분마다 평균 압력이 범위의 1e-12 이하 | 뜨거운 쪽 2.7708 W/m, 찬 쪽 2.7701 W/m, 수지 2.6e-4; 공기층마다 Nu 2.16 |
| S7 | 두 예제의 저장 결과 | 등록부 물리량이거나 구조 배열; 예제가 스모크 테스트에서 실행됨 | 요구대로 |
| 고장 주입 | (a) 엔진에 T_ref = 0; (b) 중력 반전; (c) 300 K에서의 표; (d) 두 경고 코드 맞바꿈; (e) beta를 ppm/K로 읽음 | 각각 잡힘 | (a) S2 압력 1.0e2, u와 T는 움직이지 않음(3e-14): 닫힌 공동에서 T_ref는 압력만 봄; (b) S2 1.0; (c) S3 2.3e-2; (d) S5; (e) S2 0.7 |
| 열린 경계 | `tests/simcase/test_buoyant_open_reference.py`: 위의 수직 채널을 303.15 K에서; 중력을 뒤집은 같은 채널(위로 공기가 들어옴); 아래에 293.15 K, 위에 300.15 K(기준 온도 하나를 권하지 않음); 열림이 293.15 K를 말하는 상자에 팬이 350 K 공기를 불어 넣음(293.15 K를 권함); 60 × 10 mm 수평 채널, 20 mm/s와 293.15 K로 공기가 들어오고 오른쪽이 열림, 바닥을 5 W/m²로 데움, 1 mm 요소; 조용한 경우: 상자 윗면의 두 열림, T_ref로 들어오는 유입, 0.05 K 차이, 배포한 모든 부력 예제. 이들은 느린 테스트와 함께 돌고, 나중에 더한(등록하지 않은) 기본 실행이 2.5 mm의 50 mm 높이 채널, 2 mm의 수평 채널, 상자의 풀이 하나로 경고와 조용한 경우를 약 30 s에 확인함 | T_ref와 다르게 유체가 들어오는 곳에서 경고; 권한 고침 어느 쪽이든 T_ref = T_in의 유량을 상대 1e-10까지 돌려줌; 빠진 압력은 문서의 수로 계산한 값과 1e-9까지; 조용한 경우는 경고 없음 | 수직 채널: 빠진 압력 0.0805555 Pa; 유량 303.15 K에서 0.6104e-3 m²/s, 1.1864e-3에 비해; 고침 (b)와 고침 (a)의 차이 2.8e-13, 뒤집은 채널 2.8e-13; 수평 채널: 최대 속력 293.15 K에서 0.0311 m/s(조용함), 303.15 K에서 0.0526(경고); 팬 상자: 293.15 K를 권함; 두 온도: 견인력만; 윗면 두 열림: 유량이 8.2e-16까지 같음; 조용한 경우는 조용함(Linux 단일 스레드, 2026-12-24 측정) |
| 검토 | 닫힌 유체로 들어가는 알짜 유량; 온도와 열유속을 함께 받은 경계; 임계값 위에서 정지한, 아래에서 데운 유체; 온도 없는 열린 윗변으로 들어오는 유체 | 거부(`E-CONTRACT`, 유량을 알림); 거부; `W-REST-ABOVE-ONSET`; `W-BACKFLOW-TEMPERATURE` | 요구대로 |

참고:

- 연속법 키는 `load_step_count`와 `iteration_limit`이며, 엔진의 `continuation_steps`와 `newton_iterations`에 해당하는
  등록부 이름입니다.
- 두 예제 모두 전체 중력에서 바로 수렴하므로 `I-CONTINUATION`이 없습니다.

## 한계

- 엔진의 것: 정상과 층류, 기준 온도의 일정 물성을 쓰는 Boussinesq, 에너지 수지의 Taylor–Hood 발산 항, 거친 메시에서 정지
  유체의 가짜 유동([2D 부력 유동](../galerkin/buoyant_flow.md#한계) 참고).
- 열린 경계에서 기준 온도는 들어오는 유체의 온도입니다([열린 경계](#열린-경계와-기준-온도) 참고). 그러면 physmat 표는 막
  온도가 아닌 그곳에서 읽습니다.
- 유체 물성은 기준 온도에서만 얻습니다. 유동을 가로지르는 온도 의존 점성이나 전도도는 모델링하지 않습니다.
- 열전도도는 physmat 유체 표를 가리킬 수 없습니다: physmat에는 공기나 물의 전도도 표가 없습니다.
- 헤드리스: Python과 CLI만.
