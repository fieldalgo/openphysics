# 3D 문서의 자연 대류(`thermal.buoyant3d`)

[English](../../../../../packages/simcase/buoyant_flow3d.md) | **한국어**

[문서 홈](../../index.md)

`thermal.buoyant3d`는 3D에서 정상 층류 자연 대류를 풉니다. 재료 영역의 유체는 자기 부력(Boussinesq)으로 움직이고 고체
영역은 열을 전도합니다. 유동과 온도는 한 계로 함께 풉니다. [`thermal.buoyant2d`](buoyant_flow.md)의 3D 형태로, 키, 뜻,
기본값, 거부, 코드, 요약이 같으며 형상, 메시, 경계의 경로는 [`thermal.conjugate3d`](conjugate_heat.md)의 것입니다. 엔진은
[`galerkin.buoyant_flow3d.solve_buoyant_flow_3d`](../galerkin/buoyant_flow3d.md)입니다: 유체 영역의 Taylor–Hood 유동, 모든 영역의 P2 온도, 중력 연속법을
쓰는 Newton 방법. 면을 공유하지 않는 유체 영역(유리판을 사이에 둔 두 공기층)은 따로 된 부분이며, 부분마다 압력 수준이 따로
있습니다. 열률은 W 단위의 총량입니다.

한계는 엔진의 것입니다: 층류, 정상, Boussinesq(기준 온도에서 일정한 물성), 3D. 그 이상을 요구하는 문서는 이름으로
거부합니다([키](#키) 참고).

예제 둘:

- [`examples/simcase/buoyant_cube3d.json`](../../../../../../examples/simcase/buoyant_cube3d.json): 20 mm 공기 정육면체.
  `left` 면(x = 0) 299.15 K, `right` 면 287.15 K, 나머지 넷은 단열, 중력은 −y 방향. 공기의 밀도, 점성, 비열은 기준 온도
  293.15 K에서 physmat의 건조 공기 표로 얻습니다. 옆면 기준 Rayleigh 수는 1.006e4이고 Nusselt 수는 1.962입니다. 요소
  6 mm, 미지수 4,553개, 약 2초이고 [메시 점검](#메시-점검)에 약 8초가 더 듭니다. 점검은 벽 열을 4.7 % 움직여 경고합니다
  (`W-MESH-CHANGE`): 6 mm는 이 정육면체에 거칩니다(8 mm 메시는 6 %, 5 mm는 0.4 % 낮았음). `plain_energy_balance`는
  4.1e-4. 중력이 −z 방향(압출 경로의 층을
  가로지름)이면 같은 메시에서 1.01e-2로 단순 수지 경고가 나오고, 5 mm면 1.6e-3이 되지만 세 배 오래 걸립니다.
- [`examples/simcase/buoyant_double_glazing3d.json`](../../../../../../examples/simcase/buoyant_double_glazing3d.json):
  2D 이중 유리의 층을 z 방향으로 놓은 것. 4 mm 유리판(physmat의 용융 실리카) 양쪽의 20 mm 공기층 둘, y 방향 높이 40 mm
  (중력은 −y), x 방향 깊이 20 mm, 실내 쪽 면 `z0` 293.15 K, 실외 쪽 면 `z1` 273.15 K. 닫힌 유체 부분 둘; 장치를 0.0202 W가
  지나며 Nusselt 수는 2.16. 요소 10 mm, 미지수 4,639개, 몇 초. 실행에는 `W-THERMAL-LAYER`가 있습니다: Rayleigh 추정
  1.53e5에서 벽 경계층은 약 2.0 mm 두께인데 벽 셀은 10 mm까지이므로 열률이 낮습니다. 6 mm(미지수 15,315개, 약 18초)에서는
  경고가 없어지고 장치를 0.02136 W가 지납니다(Nu 2.29), 5.8 % 더 많습니다. 메시 점검은 10 mm에서 열을 11 % 움직여
  역시 경고합니다(`W-MESH-CHANGE`); 실행은 약 3초, 점검은 8초 더. 예제는 테스트를 짧게 두려고 10 mm를 지키며, 그것을
  말하는 경고가 함께 나옵니다.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/buoyant_cube3d.json"))
s = result.summary()
s["inward_heat_rate"]                    # {"left": {"value": 0.01210, "unit": "W"}, "right": ...}
s["nusselt_number"]                      # 1.962: 두 벽 사이의 Q L / (k A ΔT)
s["solver"]                              # {"name": "direct", "unknowns": 4553, "direct_limit": 68981, ...}
s["continuation"]                        # Newton이 거친 중력 단계와 그 단계에서 멈춘 선형 풀이 수
```

## 키

형상은 `3d` 구성 요소 하나의 version 1 블록이며, 필수인 `mesh.element_size`로 3D 열 종류의 경로에서 메시를 만듭니다:
평판 `layers` 피처 하나만 있으면 압출 경로이고 그 면은 `left`, `right`, `bottom`, `top`(밑면의 옆면)과 `z0`, `z1`입니다. 그
밖의 구성 요소는 meshloom(태그 `x0`~`z1`, `boundary_tags`, `selections`, 출처 이름)이나 빌더 도형을 씁니다. 메시의 면
태그가 아닌 경계 이름은 `selection:` 태그로 더합니다. 네 꼭짓점 모두 속도가 지정된 유체 사면체는 무게중심에서 나눕니다(요약이
그 수를 셉니다). 유체–고체 경계는 종류가 스스로 더하는 미끄럼 없는 벽이며 이름이 `interface`입니다. 문서는 그 이름을 경계,
선택, 태그 어디에도 쓸 수 없습니다.

`materials.<m>`: [`thermal.buoyant2d`](buoyant_flow.md#키)와 같습니다. `dynamic_viscosity`를 주는 재료는 유체이고 그 밖의
재료는 고체입니다. `isobaric_expansion_coefficient`는 있는데 `dynamic_viscosity`가 없는 재료는 거부합니다
(`E-PROPERTY-MISSING`). `mass_density`나 열용량을 주는 고체는 알립니다(`I-UNUSED-PROPERTY`).

- 고체에는 `thermal_conductivity`가 필요하며, 로컬 값이거나 이름으로 부르는 physmat 재료(`"physmat:fused_silica"`)입니다.
  라이브러리의 상수는 physmat 자신의 온도의 값이며, 그 온도가 기준 온도와 1 K 넘게 다르면 `I-LIBRARY-TEMPERATURE`로
  알립니다.
- 유체에는 `mass_density`, `dynamic_viscosity`, `thermal_conductivity`, `isobaric_expansion_coefficient`, 그리고
  `volumetric_heat_capacity`나 `specific_heat_capacity` 가운데 하나(둘 다는 안 됨)가 필요합니다. `mass_density`,
  `dynamic_viscosity`, `specific_heat_capacity`는 physmat 온도 표를 가리킬 수 있으며, 표는 기준 온도에서 평가하고 밖으로
  늘이지 않습니다(밖이면 `E-OUTSIDE-VALID`).
- 팽창 계수는 늘 숫자입니다. 없으면 실행을 거부하며, 메시지가 문서의 기준 온도에서 이상 기체에 쓸 숫자를 알려 줍니다. 유체의
  `linear_expansion_coefficient`와 `volumetric_expansion_coefficient`는 `isobaric_expansion_coefficient`를 알리며 거부합니다.

`physics.<n>`:

| 키 | 뜻 |
|---|---|
| `type` | `thermal.buoyant3d` |
| `reference_temperature` | 필수, 기본값 없음: 부력 rho beta (T − T_ref) g와 유체 물성의 T_ref |
| `gravitational_acceleration` | 필수, 기본값 없음: m/s² 단위의 `[x, y, z]`, 예: `["0 m/s^2", "0 m/s^2", "-9.80665 m/s^2"]` |
| `flow.prescribed_velocity` | `{boundary: [x, y, z]}`; 벽은 `[0, 0, 0] m/s`. 유체–고체 경계가 아닌 유체의 모든 경계에는 여기의 벽이나 `flow.traction`의 열린 경계가 필요합니다. 고체로만 둘러싸인 유체는 빈 맵 `{}`을 받습니다. 둘 다 없는 경계는 이름으로 거부하며(`E-KEY-MISSING`) 기본으로 열려 있지 않습니다 |
| `flow.traction` | `{boundary: [x, y, z]}`, 열린 경계(견인력 0이 열린 경계) |
| `flow.body_force_density` | N/m³ 단위의 `[x, y, z]`, 부력 밖의 힘 |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | 정상 3D 열 문서와 같음 |
| `stabilization` | `"supg"`(기본값) 또는 `"none"` |
| `load_step_count` | 중력 단계의 최대 수(기본값 8: 먼저 전체 중력에서 Newton, 이어 g/2^(n−1) … g) |
| `iteration_limit` | 중력 단계마다의 Newton 반복(기본값 30) |

`results.mesh_check`: `false`이면 [메시 점검](#메시-점검)을 빼고, 없거나 `true`이면 합니다.

해석기 키는 없습니다: 해석기는 크기로 고릅니다([해석기](#해석기) 참고).

이름으로 거부(`E-CONTRACT`): `element_order`(온도는 P2), `flow.model`, `radiation`, `enclosure_radiation`,
`natural_convection`, `turbulence`, `initial_temperature`, 항목에 쓴 재료 키, `results.plots`, `single`이 아닌 해석.
`2d` 구성 요소는 그 `dimension`에서 거부합니다(`thermal.buoyant2d`의 것입니다).

<a id="adjacent-walls"></a>서로 맞닿은 면이 다른 온도이면(`left` 299.15 K와 `bottom` 287.15 K) 거부합니다(`E-CONTRACT`,
"conflicting corner temperatures"): 둘이 공유하는 모서리가 두 온도를 갖게 됩니다.

같은 메시 면 위의 두 이름은 둘을 모두 알리며 거부합니다(`E-CONTRACT`). 3D에서는 메시 면 하나가 이름 하나를 가지므로 유동
이름과 열 이름을 포함해 어떤 두 이름에도 해당합니다: 벽 선택과 그 한 옆면의 온도를 함께 쓰려면 온도의 면을 따로 선택으로
만들고, 같은 면의 열유속과 대류는 이름 하나로 줍니다.

## 해석기

연립계는 직접 풀이 한도인 미지수 68,981개까지는 희소 LU(`"direct"`)로, 그 위로는 엔진의 반복 한도 154,457개까지 유연
GMRES(`"gmres"`, 엔진의 블록 전처리기)로 풉니다. 요약의 `solver`가 이름, 이유, 미지수, 한도를 알려 줍니다. 직접 풀이 한도
위이면 `I-ITERATIVE-SOLVE`가 `mesh.element_size`에서 미지수와 한도와 함께 알립니다.

두 한도 모두 엔진 자신의 것(`MAX_DIRECT_UNKNOWNS`와 `MAX_ITERATIVE_UNKNOWNS`)이며 엔진에서 읽고, 엔진의 G10 행에서
나옵니다([크기](../galerkin/buoyant_flow3d.md#검증)): Ra 1e4의 옆면을 데운 정육면체 가운데 해석기마다 13 GiB와 60분 안에
푼 가장 큰 것, `"direct"`는 n = 12(6.06 GiB, 20.0분), `"gmres"`는 n = 16(2.71 GiB, 10.6분). 종류의 직접 풀이 한도에 대해
등록한 규칙은 메모리 안에서 `"gmres"`가 `"direct"`보다 빨라지는 크기입니다. G10 행은 그 크기를 주지 않습니다: 두 해석기로
모두 잰 단 하나의 크기인 미지수 68,981개에서 이미 `"gmres"`가 더 빨랐습니다(4.2분, 1.26 GiB). 그래서 종류는 엔진의 직접
풀이 한도를 지키며, `"gmres"`가 더 빨라지는 크기는 재지 않았습니다.

풀이 전에 `mesh.element_size`에서 `E-MESH-COUNT`로 거부: 반복 한도 위("use a larger mesh.element_size"), 그리고
`"gmres"`에 필요한 PyAMG 없이 직접 풀이 한도 위("install galerkin[amg]", 또는 더 큰 요소 크기).

종류는 해석기를 스스로 바꾸지 않습니다. 직접 풀이로도 풀 수 있는 계(엔진의 직접 풀이 한도 이하이며, 종류의 한도가 그보다
낮을 때만 생김)에서 `"gmres"` 풀이가 멈춘 선형 풀이와 함께 멈추면, `E-CONTINUATION-STOPPED`가 그렇게 알립니다: "the direct
solve would fit this size (N unknowns, at most about 6.1 GiB: the engine measured 6.06 GiB at 68,981): solve with a
larger mesh.element_size, or below the direct size limit". 메모리는 한도에서 `"direct"`를 잰 G10의 행이며, 더 작은 계는 덜
씁니다. 오차 추정의 반복 풀이가 수렴하지 않아 `"gmres"` 풀이를 거부하면, `solver="direct"`를 쓰라는 엔진의 조언 뒤에 문서에는
해석기 키가 없다는 문장이 붙습니다: `"direct"`는 직접 풀이 한도 이하에서 고르므로 더 큰 `mesh.element_size`로 이릅니다.

## 메시 점검

결합 풀이 한 번으로는 그 메시가 충분히 고운지 알 수 없습니다. 옆면을 데운 정육면체와 얕은 상자의 거친 메시에서 벽 열은
에너지 수지와 열 경계층 경고가 조용한 채로 6~32 % 낮았고, 더 고운 메시에서 온도만 다시 풀면 많아야 0.1 % 움직였습니다:
오차는 속도에 있습니다. 그래서 `results.mesh_check`가 `false`가 아니면 모든 실행이 유동을 다시 풉니다: 푼 온도의 부력을
체적력으로 고정한 Stokes를 문서의 메시와 그 메시를 여덟으로 나눈 메시(모든 사면체를 모서리 중점에서 자름)에서 풀고, 각
속도로 온도를 풉니다. 두 메시에서 같은 과정을 밟으므로 Stokes가 빠뜨리는 것(관성)이 지워지고 둘은 메시로만 다릅니다.
전체 벽 열(지정 온도 경계, 대류, 열유속, 열원을 지나는 열의 크기 합의 절반)이나 온도 범위가 2.3 % 넘게 바뀌면
`mesh.element_size`의 `W-MESH-CHANGE`이며 요소 크기 절반을 권합니다. 문서 자체의 결과는 바뀌지 않고, 요약의
`mesh_check`가 변화, 더 고운 유동의 미지수, 걸린 초를 알립니다.

방법, 문턱, 크기는 판정할 사례 전에 옆면을 데운 정육면체, 얕은 상자, 데운 판의 메시 16개에서 골랐습니다:

| | 기준과 1 % 안인 실행 | 5 % 넘게 틀린 실행 |
|---|---|---|
| 여덟으로 나눈 변화 | 0.83~0.99 % (메시 3개) | 5.37~55.22 % (메시 9개) |
| 크기의 2/3로 다시 짠 변화 | 0.01~0.86 % | 0.00~36.08 % (40 mm 정육면체를 26.7 mm로 다시 짜면 같은 셀 하나 메시) |

문턱은 0.99 %와 5.37 %의 기하 평균입니다. 1~5 % 틀린 메시는 2.5~3.6 %로 읽혀 경고가 나기도 하고 안 나기도 합니다.
점검은 더 고운 유동의 미지수가 108,676개 이하일 때 합니다(스레드 하나로 48.8 s, 1.15 GB; 99,128개는 61.4 s, 2.01 GB).
메시 16개에서 문서 자체 풀이의 0.3~4.2배가 걸렸습니다. 그 위이거나 `results.mesh_check: false`이면
`I-MESH-CHECK-OFF`가 메시 오차를 재지 않았음과 재는 방법(요소 크기 절반으로 다시 풀어 비교)을 알립니다. 반복 Stokes
풀이는 하지 않습니다. 온도가 반올림까지 균일하면(범위가 1e3 eps |T| 이하) 비교할 것이 없고 요약이 그렇게 알립니다; 300 K에서 1 mK 범위는 판정합니다.

## 진단과 오류

| 코드 | 언제 |
|---|---|
| `I-CONTINUATION` | Newton이 전체 중력에서 바로 수렴하지 않아 중력을 단계적으로 올림; 메시지가 단계(g의 비율, 반복, 잔차, 그리고 있으면 멈춘 선형 풀이)를 나열 |
| `I-ITERATIVE-SOLVE` | 연립계가 직접 풀이 한도 위여서 `"gmres"`로 풂; `mesh.element_size`에서, 미지수와 한도와 함께 |
| `W-NON-BOUSSINESQ` | 유체에서 beta · max\|T − T_ref\|가 0.1을 넘음(엔진의 경고); `reference_temperature`에서 |
| `W-TURBULENCE-LIKELY` | 유체 영역의 Rayleigh 추정이 1e8을 넘음(엔진의 경고); `gravitational_acceleration`에서 |
| `W-REST-ABOVE-ONSET` | 아래에서 데운 유체 영역의 Rayleigh 추정이 임계값 위인데도(영역이 축에 맞는 상자이고 중력이 한 축을 따르며 사방이 벽이면 폭 대 높이 A에서 닫힌 상자의 값 (A = 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4: 201,250, 17,181, 5,637, 3,393, 2,674, 2,077, 1,847, 1,761; 이 엔진으로 전도 상태에서 가장 작은 실수 고윳값의 부호를 이분해 재고 정육면체의 메시 인수로 보정; 그 사이는 로그–로그로 읽고 표 밖에서는 끝값; 좁은 쪽 폭을 씀; 다른 모양 여섯에서 읽은 값은 각자 잰 임계보다 1.0~6.6 % 높았음), 아니면 무한 층의 1708) 정지해 있음: Newton이 보통 불안정한 정지 상태를 찾음. 엔진은 유동이 정지해 있을 때(max\|u\| L / alpha가 1 아래), 또는 벽 열이 전도 열과 1 % 안이고 그곳에 정지 상태가 있을 때(전도장의 부력에 회전이 없음: \|grad T × g\|의 체적 평균이 \|grad T · g\|의 그것의 1e-6 아래) 이 경고를 냄; 옆면을 데우거나 모서리를 식힌 상자에는 정지 상태가 없어 내지 않음. 문서에는 초기 상태가 없어 어떤 문서 키로도 대류 상태에 이르지 못함; 메시지가 Python 경로를 알림: 소용돌이 하나 모양의 체적력으로 `galerkin.buoyant_flow3d.solve_buoyant_flow_3d`를 풀고, 이어 `initial=`. 유동이 움직이면 메시지는 결과를 정지 상태라 부르지 않음 |
| `W-ROUNDING-RESOLUTION` | 온도 차이가 절대 수준 온도의 반올림보다 작음: 대류가 있든 없든 속도가 적어도 대략 eps T0 / dT만큼 틀릴 수 있음; Newton이 그 항들의 반올림보다 위에서 멈췄으면 메시지가 어디서 멈췄는지 알리고 대신 STOP_ERROR × eps T0 / dT를 밝힘; `prescribed_temperature`에서 |
| `W-HYDROSTATIC-LOAD` | 엔진의 "hydrostatic load:": 압력이 받쳐 주는 하중(`flow.body_force_density`의 rho g 같은 균일한 체적력)이 운동량 행의 척도를 채워 유동 자신의 항의 1e4배를 넘으므로, Newton 허용 오차가 그 비의 약 1e-10배까지의 속도 오차를 허용함; `flow`에서. 2D 종류에는 이 코드가 없음 |
| `W-OPEN-BOUNDARY` | 속도도 견인력도 없는 유체 면이 열린 경계라는 엔진의 경고, 그 수와 함께; `flow`에서. 그런 경계는 풀이 전에 이름으로 거부하므로 문서로는 이르지 않음; 엔진이 언젠가 내면 코드가 엔진의 문장을 지킴 |
| `W-THERMAL-LAYER` | 엔진의 "thermal layer under-resolved:": Rayleigh 추정이 1e3 위인 유체 영역에 경계층 L Ra^(-1/4)의 2.6674배(엔진의 G13이 보정한 계수)보다 두꺼운 벽 셀(고정 벽이나 대류 벽에 면이 있는 유체 사면체의 3V/A)이 있음; 메시지가 경계층과 가장 두꺼운 벽 셀을 알림; `mesh.element_size`에서. 이 확인을 통과한 메시도 벽 열이 몇 퍼센트 틀릴 수 있음(엔진의 [한계](../galerkin/buoyant_flow3d.md#한계)). 전도장이 중력 방향으로 내려가며 회전이 없으면(위에서 데우고 옆이 단열) 내지 않음: 안정한 층 |
| `W-CONVECTION-CORNER` | 대류 경계가 지정 온도와 만나는 곳의 요소가 그 heat_transfer_coefficient에 비해 거침; 메시지가 남는 열을 대류 열률의 비율로, 그리고 요소 크기를 다른 열 종류처럼 알림. 3D에서는 이 어림이 실제 초과분의 약 절반으로 재어졌으므로(303.15 K로 고정한 면 옆을 h = 500 W/(m² K)로 식힌 20 mm 공기 상자: 6 mm에서 0.075 W에 0.032 W 어림) 메시지가 하한이라 부름: 그 크기로 다시 풀어 비교하세요. 대류의 `heat_transfer_coefficient`에서 |
| `W-TEMPERATURE-OUTSIDE-DATA` | 엔진의 "temperature outside its data:": 열원이나 들어오는 열유속이 허용하지 않는 곳에서 푼 온도가 가장 낮은 지정 온도나 주변 온도 아래로, 또는 가장 높은 것 위로 감. 그래서 경계층이 풀리지 않음(2D 엔진의 규칙, galerkin.conjugate_heat의 문장); `mesh.element_size`에서 |
| `W-PRESCRIBED-FLOW` | 속도를 지정한 경계를 지나는 푼 유량이 지정한 유량과 1 % 넘게 다름: 모서리 점이 다른 이름의 속도를 지키는데 경계의 요소가 너무 적어 그것을 메우지 못함(유체층을 가로지르는 셀 하나나 둘); m³/s로, `flow.prescribed_velocity.<이름>`에서. 요약의 `prescribed_flow`가 두 유량을 알림 |
| `W-CELLS-ACROSS` | 엔진의 "cells across:", 유동 해석기의 규칙(galerkin.stokes3d): 메시가 막은 통로, 또는 마주 보는 미끄럼 없는 벽(유체–고체 경계면 포함) 사이 틈을 가로지르는 셀이 1.5개보다 적음; 유체 부분마다 한 번. 9 mm 공기층 둘 사이에서 데운 판은 층마다 셀 하나이면 15 % 뜨겁게 나옴. `mesh.element_size`에서 |
| `W-MESH-CHANGE` | [메시 점검](#메시-점검): 온도를 고정하고 다시 푼 유동이 문서의 메시와 그것을 여덟으로 나눈 메시 사이에서 전체 벽 열이나 온도 범위를 2.3 % 넘게 바꿈; 메시가 옳다고 확인되지 않음. `mesh.element_size`에서, 요소 크기 절반을 권함 |
| `I-MESH-CHECK-OFF` | 메시 점검을 하지 않음: `results.mesh_check`가 `false`이거나, 더 고운 유동이 미지수 108,676개 위이거나, 점검 자체의 풀이가 거부됨; 메시지가 메시 오차를 재는 방법을 알림. `results.mesh_check`에서 |
| `W-OPEN-REFERENCE` | 2D 종류의 규칙: 유체 부분의 열린 경계(`flow.traction`)가 중력 방향으로 높이를 가지며 들어오는 유체의 온도가 `reference_temperature`와 다름(지정 온도가 있는 유입 경계에서 유입으로 가중한 평균, 없으면 열린 경계의 지정 온도, 그것도 없으면 들어오는 유체 전체). 견인력은 바깥 유체를 `reference_temperature`로 두므로 정수압 기둥 rho beta (T_ref − T_in) \|g\| dh가 빠짐; 그것이 rho beta (T_max − T_min) \|g\| dh의 1e-2를 넘으면 경고. 293.15 K 공기가 들어오는 높이 40 mm의 열린 통로는 `reference_temperature` 298.15 K에서 다른 경고 없이 유량이 48 % 적었음. 2D와 달리 문서가 열린 곳 사이에 준 견인력 차이는 빼지 않음. `reference_temperature`에서, 들어오는 온도를 권함 |
| `W-BACKFLOW-TEMPERATURE` | 지정 온도가 없는 경계로 유체가 들어옴: 자연 조건이 주는 온도를 가져오며 `reference_temperature`가 아님. 수렴한 상태에서 나오는 엔진의 "inflow without temperature:"이며 유입의 비율을 알림; `flow`에서. 풀이 뒤에 나오며 `--strict`가 셈(종료 코드 3) |
| `W-ENERGY-BALANCE` | 엔진의 "plain energy balance:": `plain_energy_balance`가 1e-2를 넘어 벽 열률이 대략 그 비율만큼 틀림(메시를 곱게); 또는 상대 에너지 수지가 1e-2를 넘음(2D처럼 너무 거친 메시). `mesh.element_size`에서. 온도가 반올림까지 균일하면(범위가 1e3 eps \|T\| 이하) 판정하지 않음: 열률이 반올림임 |
| `W-BUOYANT-ENGINE` | 엔진의 그 밖의 경고, 곧 따로 정한 코드가 없는 경고: 메시지는 엔진의 문장 그대로이며 물리 항목에서 |
| `I-LIBRARY-TEMPERATURE` | physmat의 상수 값이 기준 온도와 1 K 넘게 다른 온도의 값 |
| `E-MESH-COUNT` | 연립계가 반복 한도 위이거나, PyAMG 없이 직접 풀이 한도 위([해석기](#해석기) 참고) |
| `prescribed_temperature`의 `E-CONTRACT` | 엔진의 "rounding refuses this solve": 온도 차이가 1e-3보다 큰 eps T0 / dT까지만 풀려 어떤 밝힌 정확도도 성립하지 않음(593 K에서 약 1.3e-10 K보다 작은 차이); 메시지는 엔진의 이유. 가까운 수준에서 잰 온도나 더 큰 차이로 푸세요 |
| `E-CONTINUATION-STOPPED` | 어떤 경로도 전체 중력에 닿지 못함. 메시지가 도달한 g의 가장 큰 비율, 마지막 잔차, `"gmres"`이면 멈춘 선형 풀이 수를 알림; 오류에 `fraction`, `residual`, `steps`(비율, 반복, 잔차, 수렴, 멈춘 선형 풀이), `stalls`가 있음. 잔차가 아직 떨어지는데 반복을 다 쓰면 수렴하지 않은 것으로 셈. 잔차를 맞춘 상태도 엔진이 "the velocity or the temperature is not converged"를 찾거나, `"gmres"`에서 "the error estimate's iterative solve did not converge"이면 거부하며, 메시지가 엔진의 이유를 담음. `mesh.element_size`에서: Newton은 수렴했으나 `"gmres"`에서 그 뒤의 확인(온도 일치, 전도 열)을 위한 반복 풀이가 수렴하지 않아 확인을 모름; 더 큰 `mesh.element_size`가 `"direct"`에 닿음. 결과는 쓰지 않음 |

엔진이 내는 것으로 알려진 경고는 저마다 자기 코드에 대응합니다. 따로 정한 코드가 없는 경고는 버리지 않고 실행을
멈추지도 않으며 `W-BUOYANT-ENGINE`이 됩니다. 경고 수준 아래에서 반올림에 멈춘 것은 엔진의 결과(`stopped_at_rounding`)에는
기록되지만 요약에는 없습니다.

## 결과

배열은 [`thermal.conjugate3d`](conjugate_heat.md)의 것(절점 좌표, 사면체, 영역, 변을 포함한 P2 온도, 열유속, 셀 Peclet 수,
유동 부분 메시와 그 속도·압력)에 유동 절점마다 유체 부분을 주는 `flow_node_part`를 더한 것입니다.

요약에 있는 것:

- 경계마다 들어오는 열(`inward_heat_rate`, W), `temperature_agreement`, `relative_energy_balance`,
  `plain_energy_balance`. `relative_energy_balance`는 엔진이 공개하는 수지입니다: 들어온 열에서 나간 엔탈피와 항
  −∫ rho c_p T div u를 뺀 것을 총 열로 나눈 값. `plain_energy_balance`는 그 항이 없는 같은 값이며, Taylor–Hood의 이산 발산
  때문에 0이 아닙니다(중력이 −z 방향인 10 mm 정육면체에서 공개 수지 2.4e-12, 단순 수지 3.3e-2). 종류 자신의
  `W-ENERGY-BALANCE` 확인은 공개 수지를 읽고, 단순 수지에 대한 엔진의 경고도 같은 코드입니다;
- 유체가 경계마다 실어 나르는 열(`outward_enthalpy_flow`), `volumetric_flow_rate`, `energy_balance`(열원, 전도로 들어온 열,
  엔탈피 유출);
- 유체 영역마다 `rayleigh_number`: 엔진의 추정 g beta dT L³ / (nu alpha). dT는 영역의 온도 범위, L은 g 방향의 크기입니다;
- `nusselt_number`: 지정 온도 경계가 정확히 둘이고 서로 평행한 평면이며 둘이 모든 열을 나를 때만 있습니다: 뜨거운 면이
  들어오는 열(들어오는 모든 양의 열률, 열원, 유체가 실어 온 엔탈피)의 99.9 % 이상을 받고, 찬 면이 나가는 열의 99.9 % 이상을
  내놓아야 합니다. 그때 값은 Q L / (k_fluid A ΔT)이며, Q는 뜨거운 면이 받은 열(기울기가 아니라 그 고정 자유도의 반력 열률), L은 두 평면 사이 거리, A는 뜨거운 면의
  넓이, ΔT는 두 온도의 차, k_fluid는 유체의 전도도(모든 유체 영역에서 숫자 하나)입니다. 두 평면 사이에 고체 층이 있으면(이중
  유리) 장치를 그 전체 두께의 공기를 지나는 전도와 비교합니다. 그 밖에는 없고 `nusselt_number_note`가 이유를 알립니다;
- `fluid_parts`(영역, 유동 절점, 닫힘), `continuation`(시도한 모든 중력 단계와 그 멈춘 선형 풀이), `newton_residuals`,
  `material_values`, `maximum_speed`, `temperature_by_region`, `maximum_cell_peclet_number`;
- `solver`(이름, 이유, 미지수, 직접 풀이 한도), 그리고 `"gmres"`이면 `gmres`(선형 풀이마다의 평균·최대 반복, 선형 풀이 수와
  멈춘 수);
- `pressure_note`: 닫힌 부분마다 압력은 그 부분에서 평균 0이므로 닫힌 두 부분의 압력 수준은 비교할 수 없습니다. 열린
  경계가 있는 부분은 옮기지 않습니다. T_ref에서의 정수압 rho g · x는 들어 있지 않습니다.

## 검증

등록한 기준 K1–K11(코드보다 먼저 등록, 보정 둘)은 `tests/simcase/test_buoyant_flow3d_documents.py`에 있습니다. Linux에서
2026-12-25에 스레드 하나로, 최종 엔진(크기 한도와 보정한 열 경계층 경고)에서 측정했습니다.

| 기준 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| K1 엔진과 같음 | 정육면체와 이중 유리 예제 대 실행의 메시에서 직접 부른 `solve_buoyant_flow_3d`(입력은 테스트가 physmat에서 직접 얻음) | 속도, 압력, 온도, 열률이 비트 단위로 같음(SHA-256) | 같음, 연속법 기록도 |
| K1 에너지 행 | 중력이 −z 방향인 10 mm 정육면체 | 종류의 `W-ENERGY-BALANCE` 확인이 공개 수지를 읽음 | 공개 2.4e-12, 단순 3.3e-2: `W-ENERGY-BALANCE` 하나(엔진의 단순 수지 경고), 종류의 확인에서는 없음 |
| K2 해석기 전환 | 2.1 mm와 2 mm 정육면체(세기만 하고 풀지 않음), 요소 크기로 얻는 직접 풀이 한도 68,981 양쪽의 가장 가까운 수; 한도를 낮춘 `"gmres"`, n = 2(기본 묶음)와 n = 6(느린 묶음); PyAMG 없음; 반복 한도 위 | 해석기와 `I-ITERATIVE-SOLVE`가 말한 대로; `"gmres"`가 `"direct"`와 1e-7 안; 설치 안내가 있는 `E-MESH-COUNT` | 49,307개: direct; 99,695개: gmres와 코드; n = 2: 속도 1.5e-12, 압력 7.3e-13, 온도 5.5e-14(풀이마다 FGMRES 33회); n = 6(미지수 18,283개): 4.1e-15, 2.9e-15, 1.9e-16(풀이마다 72회); 거부는 요구대로 |
| K3 코드 | 엔진 경고마다 강제로: 열린 면, 온도 없이 열린 윗면, beta max\|T − T_ref\| 0.3, 593 K에서 3e-10 K, 10 mm 정육면체(2.0 mm 경계층에 대해 벽 셀 6.25 mm까지: 보정한 계수의 열 경계층 경고), 난류·정수압 하중·단순 수지 문턱을 낮춤, n = 3에서 아래에서 데움; 모르는 문장 | 저마다 제 경로의 제 코드, `W-BUOYANT-ENGINE`은 없음; 모르는 문장은 `W-BUOYANT-ENGINE` | 요구대로 |
| K4 켈빈 | 모든 온도에 300 K를 더한 정육면체(표는 상수로 씀) | 속도, T − T_ref, 열률이 1e-9 안; 코드가 같음 | n = 2: 8.5e-16, 9.5e-15, 3.3e-15; 예제 자신의 6 mm(느린 묶음): 1.2e-15, 9.5e-15, 5.8e-15 |
| K5 Nusselt 규칙 | 옆면을 데운 정육면체; 세 번째로 데운 면(`top`에 1 W/m²); 대류만 | 엔진에서 얻은 Q L / (k A ΔT)와 1e-12 안; 없고 이유가 있음 | 마지막 자리까지 같음(1.96179564614002), 반력 열률에서; 없고 이유가 있음 |
| K6 거부 | 거부하는 모든 키, 빠진 유체 물성, 표인 beta, c_p 두 형태, 2D 구성 요소, `interface` 경계, 그림, single이 아닌 해석, 유동 조건 없는 경계, 다른 온도로 맞닿은 면 | 말한 코드와 경로 | 요구대로 |
| K7 연속법 | n = 2에서 −z 방향 정육면체 중력의 10배; `"gmres"`로 강제한 멈춘 선형 풀이; 잔차를 맞춘 상태에 대한 엔진의 두 거부, 엔진의 문장 그대로 | 다섯 항목 단계의 `I-CONTINUATION`; `E-CONTINUATION-STOPPED`가 멈춘 수를 가짐 | 1 → 0.25, 0.5, 1 g로 올림; 멈춤이 그 단계와 거부에 기록되고 직접 풀이 문장이 있음; 두 거부 모두 `load_step_count`에서 엔진의 이유와 함께 `E-CONTINUATION-STOPPED`, `"gmres"`의 것에는 해석기 키가 없다는 문장 |
| K8 고장 주입 | 접두어 표에서 항목 하나씩 뺌; 단순 수지를 읽는 에너지 코드; 99.9 % 확인이 없는 Nusselt 규칙 | K3, K1 에너지 행, K5가 각각 실패 | 각각 잡힘 |
| K9 2D는 그대로 | `thermal.buoyant2d`의 예제와 S 테스트 | 결과가 비트 단위로 같음; 테스트는 그대로 | 두 2D 예제의 속도, 압력, 온도, 반력 열률이 이 종류 전의 엔진 커밋과 비트 단위로 같음(SHA-256); 테스트는 그대로(보정 1의 코드 없는 경고 변경은 이미 main에 있었음) |
| K10 문서와 예제 | 두 3D 예제의 JSON이 그 dict와 같음; 영어와 한국어 문서 | 예제 표와 링크 테스트 통과 | 요구대로 |
| K11 반올림 | n = 2 정육면체, 593.15 K에서 벽 온도 차 1e-6 K와 1e-10 K, 같은 차의 0 K 엔진과 비교(문서는 0 K를 거부) | 1e-6 K: 1e-7 안, 경고 없음; 1e-10 K: `prescribed_temperature`의 `W-ROUNDING-RESOLUTION`, 밝힌 분해능이 잰 속도 오차 이상 | 1e-6 K: 1.1e-15, 경고 없음(0 K와 같음). 1e-10 K: 등록했으나 미충족: 엔진이 풀이를 거부하므로(eps T0 / dT = 1.3e-3, 한도 1e-3 위) 종류도 `prescribed_temperature`에서 `E-CONTRACT`로 거부함; 사후로 3e-10 K(4.4e-4)는 코드를 주며 밝힌 값 4.4e-4 대 잰 값 2.8e-11 |

참고:

- 연속법 키는 `load_step_count`와 `iteration_limit`이며, 엔진의 `continuation_steps`와 `newton_iterations`에 해당하는
  등록부 이름입니다.
- 두 예제 모두 전체 중력에서 바로 수렴하므로 `I-CONTINUATION`이 없습니다. 정육면체 예제에는 `W-MESH-CHANGE`가, 이중 유리에는
  `W-THERMAL-LAYER`, `W-MESH-CHANGE`(위의 예제 참고)와 `I-LIBRARY-TEMPERATURE`가 있습니다.
- Rayleigh 추정이 1e4인 10 mm 정육면체(n = 2)에는 `W-THERMAL-LAYER`가 있습니다. K4는 두 실행의 코드를 비교하며, 같습니다.
- K2(가벼운 것), K3, K4(가벼운 것), K5, K7, K11의 메시는 10 mm 정육면체(n = 2)이며, 기본 테스트를 짧게 두려고 등록 뒤에
  골랐습니다. 예제 자신의 6 mm 메시의 K4와 n = 6의 K2는 느린 묶음에 있습니다.

### 틀린 답 알리기 (두 번째 등록, 2026-12-31)

이 고침 전에는 앞선 시험 사례의 메시 23개가 경고 없이 5 % 넘게 틀렸습니다(대류 면 옆의 고정 면, 셀 하나를 가로지르는 입구, 옆면을
데운 상자의 거친 메시, 틈마다 셀 하나인 데운 판). 중력 0은 거부되었고 움직이는 유동은 정지라 불렸습니다. 위의 고침은
코드보다 먼저 기준과 함께 등록했고, 그 23개가 아닌 새 사례 17개(다른 상자, Ra 2.3e5의 물, Ra 1e5의 공기 정육면체,
중심에서 벗어난 판, 덕트, 열린 통로)로 판정했습니다. 틀림: 기준과 5 % 넘게 다름; 맞음: 1 % 안; 경고: `W-ROUNDING-RESOLUTION`
밖의 모든 `W-` 코드. 기준값: 40 mm 정육면체는 Ra 1e5의 Tric 등, 유동을 움직이는 것이 없으면 정확한 전도, 중력 0의 모서리
상자는 2D 전도 풀이, 관측 차수가 1.5~2.5 안이면 가장 고운 두 메시의 Richardson(덕트: 1.59). 옆면을 데운 상자, 물 상자,
판은 차수가 밖이었고 더한 더 고운 메시가 거부되거나(2.0 mm에서 수렴 안 함) 반대로 움직였으며, 중력 있는 모서리 상자는
고운 메시가 거부되었습니다(2.5 mm 수렴 안 함, 2.2 mm 크기 한도 위). 그곳에서는 가장 고운 푼 메시에서 5 % 넘게 떨어진
메시를 틀림으로 세고 맞음은 세지 않습니다. 코드 82631f86ae, 2026-12-31, 스레드 하나로 잼.

| 기준 | 관문 | 잰 값 |
|---|---|---|
| R-A1 모서리 | 모서리 상자(중력 있고 없음)의 틀린 메시마다 `W-CONVECTION-CORNER`나 `W-TEMPERATURE-OUTSIDE-DATA` | 틀린 메시 8개 중 8개에 `W-CONVECTION-CORNER`, 6개에는 `W-TEMPERATURE-OUTSIDE-DATA`도(중력 0 모서리 상자는 2.5 mm에서도 11.9 % 높음) |
| R-A2 다른 곳에는 없음 | 그런 모서리가 없는 상자의 맞는 메시에는 두 코드가 없음 | 그 메시 32개 어디에도 없음 |
| R-A3 모서리의 권고 | 권한 크기로 다시 풀면 5 % 안이거나 다시 경고 | 권한 크기 2.1, 1.6, 1.2 mm는 종류의 크기 한도 위(미지수 274,680~901,722개, 한도 154,457)라 거부됨: 등록, 미충족. 말없이 틀린 채 남은 메시는 없음; 크기를 반으로 줄이면 중력 0 모서리 상자가 69 %에서 30 % 높음으로, 3 mm와 2.5 mm에서 11.9 %로 줄었음 |
| R-B1 입구 유량 | 5 % 넘게 다르면 `W-PRESCRIBED-FLOW`, 1 % 안이면 없음(6 mm 유체층에 셀 1, 2, 3개) | 6 mm(셀 하나): −50 %, 경고; 3, 2, 1.5, 1.2 mm: 정확, 조용 |
| R-B2 그 권고 | 경고가 권한 대로 다시 풀면 1 % 안 | 2 mm(셀 3개): 정확 |
| R-CD1 거친 메시 | 틀린 메시마다 경고 | 15개 중 15개, 등록한 메시 11개와 다시 푼 것 4개(점검 크기 위에서 다른 경고 없이 남은 것 없음) |
| R-CD2 맞는 메시는 조용 | 맞는 메시 10개 이상, 경고 없음 | 맞는 메시 12개, 조용 10개; Ra 2000에서 아래를 데운 정육면체는 두 메시 모두 `W-REST-ABOVE-ONSET`: 등록, 미충족(경고의 임계는 무한 층의 1708; 닫힌 정육면체는 약 3400) |
| R-CD3 그 권고 | 권한 크기로 다시 풀면 5 % 안이거나 다시 경고 | 12개 중 12개(옆면을 데운 상자 20 mm: −32.6 % → 10 mm에서 −8.8 %, 다시 경고, → 5 mm에서 −1.1 %) |
| R-UL 층류의 위쪽 | Ra 1e5 이상 메시 4개 이상, 위와 같이 판정 | 13개(공기 정육면체 Ra 1e5: 13.3 mm −5.2 % 경고, 5 mm −0.07 % 조용; 물 Ra 2.3e5) |
| R-E1 중력 0, beta 0 | 풀림; 속도 정확히 0; 열이 정확한 전도와 1e-8 안; 경고 없음 | 실행 6개: u = 0, 많아야 5.1e-14, 경고 없음 |
| R-E2 중력 0의 강제 유동 | 전도가 아님: max \|u\| ≥ 0.025 m/s; 입구 유량은 R-B1처럼 | 0.104~0.107 m/s; 유량 정확 |
| R-F1 거짓 정지 없음 | 정지 상태가 없는 곳에 `W-REST-ABOVE-ONSET` 없음 | 옆면을 데운 상자, 모서리 상자, Ra 1e5 정육면체에 없음 |
| R-F2 실제 정지 | Ra 6000에서 아래를 데워 정지로 남은 정육면체는 경고, Ra 2000은 조용 | Ra 6000: max\|u\| L / alpha 0.33과 0.043, 경고; Ra 2000도 경고: 등록, 미충족 |
| R-G1 정체한 확인 | Newton 뒤 정체한 풀이는 `DocumentError`, 맨 예외가 아님 | 강제 정체: `mesh.element_size`의 `E-CONTINUATION-STOPPED` |
| R-P 주입 | 고침을 하나씩 빼면 시험이 실패 | 9개 중 9개 |
| W-OPEN-REFERENCE | `reference_temperature`에서 벗어난 열린 통로가 다른 경고 없이 5 % 넘게 틀리면 옮김 | 298.15 K에서 경고 없이 유량 48 % 적음: 옮김 |

정지 경고의 임계는 위의 R-CD2와 R-F2 뒤, 코드 전에 등록했습니다: 엔진으로 잰 종횡비 표에서 얻는 닫힌 상자의 값
(`W-REST-ABOVE-ONSET` 참고). 높이 20 mm의 아래에서 데운 상자를 임계의 0.85배와 1.15배, 5 mm와 3.3 mm 메시에서 판정:

| 기준 | 관문 | 잰 값 |
|---|---|---|
| J1 정사각 상자 A = 1, 2, 2.5 (2.5는 자기 임계 1,872와 비교) | 0.85배에서 경고 없음; 1.15배에서 정지로 끝나면 `W-REST-ABOVE-ONSET` | 12개 중 11개가 요구대로(max\|u\| L / alpha 0.016~0.22); 3.3 mm의 A = 2.5, 1.15배는 수렴하지 않아 거부: 판정 불가 |
| J2 Ra 2000과 6000의 정육면체(R-F2의 사례) | Ra 2000 조용, 6000 경고 | 두 메시 모두 요구대로 |
| J3 옆면 하나를 연 정육면체, Ra 2500 | 여전히 경고(1708) | 등록, 미충족: 연 정육면체는 정지로 남지 않아(max\|u\| L / alpha 6.8, 열린 면으로 공기가 들어옴) 경고의 조건에 닿지 않음; 열린 상자의 1708은 엔진 시험이 보임(사후) |
| J4 주입 | 규칙을 빼면 시험이 실패; 엔진의 item-7 시험은 그대로 | 요구대로 |

세 번째 등록은 두 번째 외부 실행이 맞는 답의 경고 둘을 더 찾은 뒤 했고, 37cb137880에서 판정했습니다(문서 다섯의 푼 배열은 그
전과 비트 단위로 같음):

| 기준 | 관문 | 잰 값 |
|---|---|---|
| K1 정지한 키 큰 상자와 정육면체(20 × 20 × 20 mm Ra 3000; 10 × 20 × 10 mm Ra 8300; 8 × 24 × 8 mm Ra 1.4e4; 메시 10개) | `W-REST-ABOVE-ONSET` 없음 | 10개 모두 없음(키 큰 상자 둘의 가장 거친 메시에는 `W-CELLS-ACROSS`가, 하나에는 `W-MESH-CHANGE`도 남음) |
| K2 임계 위의 정지(40 × 40 × 10 mm Ra 2500; Ra 6000 정육면체) | 경고 | 4개 중 4개 |
| K3 표에 없는 모양 여섯(A = 0.33, 0.6, 0.9, 1.25, 3.5, 5)을 각자 임계의 0.85배와 1.15배, H/5에서 | 아래는 조용; 위는 정지면 경고 | 판정된 9개 중 9개 요구대로; H/5의 A = 5(둘)는 크기 한도 위, A = 3.5의 1.15배는 수렴하지 않음: 판정 불가. 사후로 H/4: A = 3.5 1.15배 경고, A = 5 0.85배 조용, A = 5 1.15배 수렴하지 않음 |
| L1 균일한 온도(상자, 덕트, 벽을 잡은 덕트, 모두 293.15 K) | `W-ENERGY-BALANCE`, `W-MESH-CHANGE` 없음 | 없음 |
| L2 1 mK로 옆을 데운 정육면체, 16 mm | `W-MESH-CHANGE` | 등록, 미충족: 1 mK에서 정육면체는 전도이고(Ra 0.8) 점검은 이루어져 3.9e-7을 잼; 1 mK가 바닥에 걸리지 않고 판정됨은 시험이 지킴 |
| M1 위에서 데운 20, 40 mm 정육면체, 6.7 mm | `W-THERMAL-LAYER` 없음 | 없음 |
| M2 같은 것에 옆면 가열(열유속: 잡은 위면 옆에 잡은 옆면은 거부됨) | 바꾸기 전과 같음 | 같음(없음) |
| N 두 번째 등록의 새 사례, 메시 35개 | 코드와 열률이 그 전과 같음 | 같음 |

고운 메시 셋이 `E-CONTINUATION-STOPPED`로 거부되었습니다(옆면을 데운 상자와 판의 2.0 mm, 모서리 상자의 2.5 mm, 모두
`"gmres"`이거나 그 가까이): 틀린 답은 없지만 그곳의 답도 없습니다.

## 한계

- 엔진의 것: 정상과 층류, 기준 온도의 일정 물성을 쓰는 Boussinesq, 에너지 수지의 Taylor–Hood 발산 항, 거친 메시에서 정지
  유체의 가짜 유동(n = 2에서 아래에서 데운 정육면체는 전도보다 1.3 % 많은 열을 나르므로 정지 경고에는 n = 3이 필요).
- 크기 한도는 엔진의 것입니다(`"direct"` 미지수 68,981개, `"gmres"` 154,457개). `"gmres"`가 더 빨라지는 크기는 재지
  않았습니다([해석기](#해석기) 참고).
- eps T0 / dT가 1e-3보다 큰 온도 차이는 거부합니다(엔진의 한도): 정육면체의 593 K에서 1e-10 K는 거부하고 3e-10 K는
  풀며 경고합니다.
- `W-THERMAL-LAYER`는 벽 셀의 두께만 경계층과 비교합니다. 엔진의 시험 묶음에서 벽 열이 2.4 %와 3.0 % 낮은 메시 둘은
  경고 없이 지나갔습니다(엔진의 G13).
- 벽과 만나는 입구의 지정 온도: 벽이 단열이면 둘이 공유하는 모서리는 입구의 온도를 갖습니다. 다른 온도로 고정한 벽은
  거부합니다("conflicting corner temperatures"). 공유 모서리가 두 온도를 갖게 되기 때문입니다. 종류에는 그런 모서리에 따로
  온도를 주는 규칙이 없습니다.
- 메시 면 하나는 이름 하나를 가집니다([키](#키) 참고).
- 압출 경로에서는 영역 이름이 재료 이름입니다: 같은 재료의 두 공기층은 유체 부분 둘을 가진 영역 하나이며,
  `rayleigh_number`는 둘에 대해 항목 하나입니다.
- 유체 물성은 기준 온도에서만 얻습니다.
- 위아래가 열리고 들어오는 온도가 없는 굴뚝은 8 mm보다 고운 메시에서 거부되었습니다(수렴하지 않음).
- 유체 부분을 움직이는 것이 없으면(그곳의 중력이나 beta가 0, 체적력 없음, 견인력 없음, 지정 속도가 모두 0) 각
  Newton 단계 뒤 그 속도와 압력을 정확히 0으로 두며, 실행은 전도입니다(2D 엔진의 규칙에 beta를 더함).
- 헤드리스: Python과 CLI만.
