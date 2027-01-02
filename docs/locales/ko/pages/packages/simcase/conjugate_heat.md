# 층류 유동 속 공액 열전달(`thermal.conjugate2d`, `thermal.conjugate3d`)

[English](../../../../../packages/simcase/conjugate_heat.md) | **한국어**

[문서 홈](../../index.md)

`thermal.conjugate2d`와 `thermal.conjugate3d`는 고체와 그 옆을 흐르는 유체를 지나는 정상 열전달을 풉니다. 문서 하나가
둘을 다 지닙니다. `flow` 블록은 유체 영역에서 층류 Stokes 또는 Navier–Stokes 풀이이고([`flow.navier_stokes2d`](flow2d.md)와
[`flow.navier_stokes3d`](flow3d.md)의 키), 그 속도가 유체 속으로 열을 나르는 동안 고체는 전도합니다. 결합은 한
방향입니다: 유동은 온도에 따르지 않습니다. 열 풀이는 2D에서 [`galerkin.conjugate_heat`](../galerkin/conjugate_heat.md),
3D에서 [`galerkin.conjugate_heat3d`](../galerkin/conjugate_heat3d.md)이며, 모든 영역의 메시 하나에서 유체–고체 경계면마다
온도가 연속입니다.

한계는 엔진의 것입니다: 일정한 물성, 층류, 부력 없음, 정상. 그 이상을 묻는 문서는 이름을 밝혀 거부합니다([키](#키)
참고).

예제 두 개:

- [`examples/simcase/conjugate_chip_channel.json`](../../../../../../examples/simcase/conjugate_chip_channel.json)(2D):
  20 × 3 mm 물 채널 바닥의 3 × 1 mm 실리콘 칩, 칩에 1e7 W/m³, 물은 왼쪽에서 5 mm/s, 300 K로 들어옵니다. 요소 0.25 mm,
  P2, 약 6 s. Studio의 2D 물리 화면이 열고 고치고 실행합니다([Studio 2D 물리](workspace.md#2d-화면의-공액-열전달)).
- [`examples/simcase/conjugate_block_duct3d.json`](../../../../../../examples/simcase/conjugate_block_duct3d.json)(3D):
  10 × 2 × 2 mm 물 덕트 바닥의 2 × 2 × 0.6 mm 구리 블록, 블록에 1e8 W/m³, 물은 10 mm/s, 300 K로 들어옵니다. meshloom
  경로의 요소 0.4 mm(사면체 5,489개), P2, 1분 안. 이 메시가 내는 두 경고의 크기를 예제의 `accept`에
  적어 두었습니다. Studio의 3D 모형 페이지가 열고 실행합니다
  ([Studio 3D](studio_3d.md#공액-열전달)).

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/conjugate_chip_channel.json"))
s = result.summary()
s["temperature_by_region"]["chip"]["maximum"]      # {"value": ..., "unit": "K"}
s["mixing_cup_temperature"]                        # 유출 경계마다
s["energy_balance"]["relative_energy_balance"]
```

## 키

기하는 구성 요소 하나인 버전 1 블록입니다: `thermal.conjugate2d`는 `2d`(평면, `depth` 포함), `thermal.conjugate3d`는
`3d`(`thermal.steady3d`의 층과 돌출 경로, 이름 붙인 선택을 쓰는 meshloom 경로). 영역과 경계 이름은 정상 열 종류의
것입니다.

모양 특징의 한 변은 둘에서 다르게 부릅니다. 3D 문서는 상자의 면을 바로 씁니다(`"water.x0"`). 2D 문서는 사각형의 변을
선택으로 부릅니다. `"selections": {"w_in": {"boundary": "water.left"}}`를 두고 `"w_in"`을 씁니다. 2D `physics` 키에
`"water.left"`를 그대로 쓰면 거부되고, 메시지에 그 형태가 나옵니다.

`materials.<m>`은 모든 영역에 `thermal_conductivity`를 줍니다. `dynamic_viscosity`도 주는 재료는 유체입니다: 유체는
`volumetric_heat_capacity`(ρc_p, J/(m³ K))와, Navier–Stokes이면 `mass_density`가 필요합니다. 모든 물성은 상수
하나이며, 온도 표나 모형은 그 경로에서 거부합니다. `linear_expansion_coefficient`를 준 유체는 거부합니다(부력은
모형화하지 않습니다). 문서에는 유체 영역과 고체 영역이 적어도 하나씩 있어야 합니다.

`physics.<n>`:

| 키 | 뜻 |
|---|---|
| `type` | `thermal.conjugate2d` 또는 `thermal.conjugate3d` |
| `flow.model` | `flow.navier_stokes2d`/`3d`(기본) 또는 `flow.stokes2d`/`3d` |
| `flow.prescribed_velocity` | 필수: `{boundary: [x, y(, z)]}`, 유체의 입구와 움직이거나 미끄럼 없는 벽. 2D의 입구는 [분포](flow2d.md#속도-분포)도 됨 |
| `flow.traction` | `{boundary: [x, y(, z)]}`, 출구(표면력 0은 열린 출구) |
| `flow.body_force_density` | `[x, y(, z)]` N/m³, 상수 |
| `prescribed_temperature` | `{boundary: T}` |
| `inward_heat_flux` | `{boundary: q}` W/m². 변을 공유하는 이름에 함께 줄 수 없으며 `convection`도 같습니다. 온도를 지정한 곳에는 둘 다 줄 수 없습니다 |
| `convection` | `{boundary: {heat_transfer_coefficient, ambient_temperature}}` |
| `heat_source_density` | 모든 영역에 값 하나, 또는 `{region: value}` W/m³ |
| `element_order` | 1 또는 2(기본 2: P2 온도, Taylor–Hood 유동) |
| `stabilization` | `supg`(기본) 또는 `none` |

메시 변을 공유하는 이름은 그 변에 같은 속도를 주어야 하며, 속도를 지정한 변의 견인력은 거부합니다.
입구가 벽과 만나는 곳처럼 두 이름이 공유하는 점은 더 작은 속도를 가지므로, 벽의 점은 멈춰 있습니다. 키의 순서는 결과에
영향을 주지 않습니다(유동 종류에서는 먼저 쓴 이름이 그 점을 갖습니다).
`flow.prescribed_velocity`도 `flow.traction`도 없는 유체 면은 미끄럼 없는 벽입니다. 선택이 변의 일부만 가리키면 그
나머지도 벽이며, `I-DEFAULT-BOUNDARY`가 이런 경계의 이름을 알립니다. 이름 붙은 경계와 공유하는 점은 벽의 속도 0을 갖습니다.
면을 여는 것은 `flow.traction`뿐이므로, 그것이 없는 입구는 거부합니다(`physics.<n>.flow.traction`에서 `E-CONTRACT`).
[`flow.navier_stokes2d`](flow2d.md)와 [`3d`](flow3d.md)는 이런 면을 응력 없는 면으로 두므로 서로 다릅니다. 2026-12-24
전에는 실행이 이 규칙과 달리 이 면도 열어 두었습니다. 그것에 기댄 문서는 그 면에 0인 `flow.traction`을 적어야 하며, 그러면
이전과 같은 결과를 줍니다. 유체–고체 경계면은 언제나 미끄럼이
없습니다(이름 `interface`는 예약). 열 조건이 없는 바깥 면은 단열입니다. 유동의 모서리 규칙은 유동 종류의 것입니다
(꼭짓점이 모두 벽에 있는 유체 요소는 나누고, 벽 옆의 입구는 지정한 유량을 나릅니다).

유체가 들어오는 경계에는 그 이름이나 그 경계를 잡는 선택의 이름으로 준 `prescribed_temperature`가 필요합니다. 입구에 그것이 없는 문서는 메시 전에 거부합니다
(`physics.<n>.prescribed_temperature`에서 `E-CONTRACT`, 경계 이름을 밝힘). 풀린 유동이 출구로도 들어오면(역류) 실행은
그 경계의 유입 몫과 함께 `W-BACKFLOW-TEMPERATURE`를 경고하고, 혼합 평균 온도는 순유량으로 잡습니다. 판정은 문서가 유동 조건(견인력이나
지정 속도)을 준 이름에서, 지정 온도가 덮지 않는 그 변에서 합니다: 입구 선택을 둘러싼 형상의 옆변은 제 이름의 출구가 아니라
그 선택으로 판정합니다(3D에서는 이름을 통째로 판정).

### 입구

입구의 온도는 들어오는 유체의 온도입니다. 같은 자리에서 고체도 끝나면 변에서 유체 부분만 이름으로 가리키십시오.

- 2D: 덕트를 형상 요소로 그리고 그 변을 고릅니다. `"selections": {"entry": {"boundary": "duct.left"}}`.
- 3D에서 `layers` 하나뿐인 형상: `<feature>.<layer>.domain.<x0|x1|y0|y1>`이 층 하나의 옆면입니다(예:
  `stack.channel.domain.x0`). `left`, `right`, `bottom`, `top`은 모든 층을 포함한 옆면 전체입니다.
- 3D meshloom 경로: 같은 이름 또는 이름 붙인 선택.

유체에만 있는 입구는 고체와 공유하는 점의 온도를 고정하지 않습니다. 그곳으로는 유체가 들어오지 않기 때문입니다(2026-12-24
전에는 고정했고, 가열한 구리판에서 그 선 하나가 1–0.06 mm의 모든 메시에서 열의 80 %를 빼냈습니다). 고체의 끝에 따로 적은
온도는 이 점을 고정합니다. 그러면 고체 옆의 요소에서는 유체가 일부 고체의 온도로 들어오므로 성긴 메시의 결과가 너무
따뜻합니다(가열한 고체의 경우). 입구 요소들이 나르는 열의 차이를 부호 없이 더한 값이 실행에서 가장 큰 열량의 1 %를
넘으면 `W-INLET-TEMPERATURE`가 알립니다. **덕트를 고체보다 앞에서
시작하십시오.** 요소를 줄이는 것으로는 대신할 수 없습니다. 출구 온도는 열수지에 다가가지만, 유체보다 열을 훨씬 잘 전하는 가열된
고체는 메시를 줄일 때마다 더 차가워지고 온도가 한 값에 멈추지 않습니다([얼마나 어긋나는가](multiphysics_document.md#2d의-식힌-부품)). 2e4 W/m²로 가열한 1 mm 구리판 위를 2 mm 높이의 물이 20 mm/s로 흐를 때, 열수지로
구한 출구 상승은 1.196 K입니다.

| 요소(2D) | 출구 상승 | 최대 상승 |
|---|---|---|
| 0.5 mm | 1.425 K | 14.88 K |
| 0.25 mm | 1.296 K | 13.39 K |
| 0.125 mm | 1.233 K | 12.57 K |
| 0.0625 mm | 1.208 K | 12.38 K |

`W-INLET-CONDUCTION`: 입구의 `prescribed_temperature`가 열의 큰 몫을 전도로 옮깁니다. 경고가 그 열량을 줍니다.

- 판과 통로에 걸친 `left`처럼 고체도 붙잡고 있고, 실행에서 가장 큰 열량의 1 % 이상이 그 끝으로 흐릅니다. 위 예에서는 판이
  200 W/m 가운데 174 W/m를 그곳에서 잃고 최대 상승이 2.2 K입니다. 유체 부분만 이름으로 가리키거나, 실제로 끝이 고정되어
  있다면 두 부분에 각각 온도를 주십시오.
- 고체를 함께 붙잡든 아니든, 5 % 이상이 유체를 거슬러 흐릅니다(위 예에서 2 mm/s이면 10 %). 덕트를 고체보다 앞에서 시작하십시오.

`W-PRESCRIBED-FLOW`: 입구를 지나는 풀린 유량이 `prescribed_velocity`의 유량과 1 % 넘게 다릅니다.
입구의 끝점이 벽이나 고체의 속도를 갖는데 요소가 너무 적어 메우지 못한 것입니다(2D 덕트를 요소 하나가 가로지르면 3분의 1을, 3D 덕트는 43 %까지 잃음).
`mesh.element_size`를 줄이세요. 요약의 `prescribed_flow`가 밖으로 나가는 유량의 `requested`와 `actual`을 줍니다.
[`flow.stokes2d`](flow2d.md), [`flow.stokes3d`](flow3d.md)와 같습니다.

`W-LAMINAR-LIMIT`(2D): 이 종류는 층류만 풉니다. 유체가 질량 밀도를 가진 한 유체의 곧은 채널 하나이면(유체 전체가 직사각형
하나이고, [`flow.navier_stokes2d`](flow2d.md#관과-채널의-레이놀즈-수)가 찾는 대로 경계면과 정지한 가장자리가 벽),
요약이 `duct_flow`를 주고, 입구 끝을 지나는 풀린 평균 속도의 레이놀즈 수 ρ v D_h / μ가 2300을 넘으면 실행이
`physics.<name>`에서 경고합니다(두 유동 모델 모두). 2300은 관의 값입니다. 평판 사이의 유동은 보통 더 높은 값에서 난류가
되므로, 채널에서는 경고가 이른 쪽으로 틀립니다. 검사와 요약 항목은 [`thermal.transient_conjugate2d`](transient_conjugate_heat.md)의
것과 같습니다. 다른 모양의 유체는 레이놀즈 수도 경고도 없으며, 그 유동이 층류가 아닐 때도 그렇습니다([한계](#한계) 참고).

`W-LAMINAR-LIMIT`(3D): 유체가 곧은 원형이나 직사각형 덕트 하나이면([`flow.navier_stokes3d`](flow3d.md#곧은-덕트의-레이놀즈-수)가 찾는 대로) 같은
값과 경고를 줍니다. 2300 위에서 수렴하지 않는 Navier–Stokes 유동은 거부문에 레이놀즈 수가 들어갑니다. 대칭면이 유체의 벽이 아닌
절반·사분의 일 모델에는 둘 다 없습니다.

이름을 밝혀 거부(`E-CONTRACT`): `radiation`, `enclosure_radiation`, `natural_convection`, `buoyancy`, `turbulence`,
`initial_temperature`, 그리고 항목의 `thermal_conductivity`나 `volumetric_heat_capacity`(이 둘은 `materials`에서
옵니다). 축대칭 구성 요소와 `results.plots`는 거부합니다. 연구는 `{"type": "single"}`입니다. 온도 미지수가
300,000개를 넘는 3D 메시는 풀이 전에 거부하고(`E-MESH-COUNT`), 유동 종류의 한계를 넘는 유동도 그렇습니다.

## 결과

`summary.json`:

- `temperature_by_region`: 영역마다 그 온도 미지수의 최솟값과 최댓값, 넓이(2D) 또는 부피(3D) 가중 평균.
- `inward_heat_rate`: 이름 붙은 경계마다 들어오는 열(3D는 W). 2D에서는 모든 열률과 유량이 깊이 1 m당 값이며 키가
  `_per_depth`로 끝납니다(`inward_heat_rate_per_depth` 등). 두 이름이 함께 고정한 점의 열은 그곳에 닿은 변의 길이(3D는 면의 넓이)로
  둘에 나눕니다. 2026-12-23까지는 먼저 적은 이름에 세어, 흐름 속에 나란한 320 K의 1.5 mm 패드 둘이 적는 순서에 따라 80.9와 48.6,
  또는 78.8과 50.7 W/m로 나왔습니다. 이제는 어느 순서에서나 79.9와 49.7 W/m입니다. 합은 바뀌지 않았습니다.
- `solid_to_fluid_heat_rate`와 `solid_balance`: 고체 영역마다 유체에 주는 열과 그 자신의 수지(열원 + 바깥 면으로
  들어온 열 − 유체로 간 열, 가장 큰 항에 대한 비).
- 유동 경계마다 `outward_enthalpy_flow`, `volumetric_flow_rate`, `mean_pressure`; `pressure_drop`(유입 경계의 유량
  가중 평균 압력에서 유출 경계의 것을 뺀 값); 유출 경계마다 `mixing_cup_temperature`.
- `mesh_dependent_mean_pressure`: 메시를 줄여도 평균 압력이 수렴하지 않는 유동 경계와, 메시를 반으로 줄일 때마다의 변화.
  [아래](#벽-옆-입구의-압력-강하) 참고.
- `energy_balance`: 열원, 전도와 이류 항, 엔진의 두 열률 항등식, `relative_energy_balance`.
- `interface_by_solid`: 유체에 닿는 고체 영역마다 경계면의 `length_per_depth`(2D) 또는 `area`(3D),
  `mean_wall_temperature`, 유체로 가는 열량, 두 `reference_temperatures`(`inlet`: 들어오는 모든 흐름의 혼합컵 온도,
  `bulk_mean`: 그것과 나가는 모든 흐름의 혼합컵 온도의 평균), 그리고 `heat_transfer_coefficient_against_inlet`과
  `_against_bulk_mean`, 곧 Q / (A (T_w − T_ref)). 둘 다 그 경계면에 대한 평균이라 길이에 따라 달라지고(입구 기준은
  크게), 위쪽에서 같은 유체에 열을 주는 다른 고체에 따라서도 달라집니다. 유체가 벽 온도에 거의 다다르는 경우 산술 평균 기준은 국소 계수보다 작게 나옵니다(등온 벽 극한의
  수로: Nu 3.87, 국소 4.86). 흐름이 둘 이상의 온도로 들어올 때(온도가 다른 두 입구, 또는 출구로 되들어오는 흐름: 이때
  들어오는 흐름 전체의 혼합컵은 벽이 보는 온도가 아님), 유체로 가는 열량이 반올림 수준일 때, 벽이 입구보다 일부는 따뜻하고 일부는 차가울 때, 차이가 반올림 수준이거나 열량과 부호가
  다를 때, 들어오는 흐름이 없을 때는 계수가 null이고 `heat_transfer_coefficient_note`가 이유를 줍니다.
- `temperature_beyond_given`: `below_coldest`와 `above_hottest`. 각각 가장 차갑거나 뜨거운 주어진 온도(지정과 주변),
  해의 극값, 그 너머로 간 `amount`, 그 `share_of_range`, 영역과 자리, `warned`(그 몫이 `W-TEMPERATURE-OUTSIDE-DATA`의
  1 %를 넘음)를 담습니다. 열원이나 열유속이 그런 온도를 허락하면 `judged: false`와 이유를 냅니다(0인 값은 없는 것으로 봄).
- `maximum_cell_peclet_number`(전체와 영역마다), 유동 모형, 요소 차수와 안정화, 모서리 나눔, `warnings`.
- `duct_flow`: 유체가 질량 밀도를 가진 한 유체의 곧은 채널(3D는 원형이나 직사각형 덕트) 하나일 때 모양, 수력 직경, 풀린 평균 속도, 레이놀즈 수
  ρ v D_h / μ, 층류 한계. 아니면 `null`. 30 × 9 mm 물 채널을 2350/18000 m/s로 흘리면 D_h 0.018 m, Re 2350입니다.

엔진 문서의 페클레 한계는 경고 둘을 냅니다: `W-CELL-PECLET-UNSTABILIZED`(`stabilization: none`에서 셀 페클레 수가
1보다 큼)와 `W-CELL-PECLET-P1-SUPG`(P1 SUPG에서 1보다 큼; 온도가 휘는 곳에서 차수 하나를 잃습니다). `relative_energy_balance`가 1e-2를 넘으면 그 값과 함께
`W-ENERGY-BALANCE`(`mesh.element_size`에서)를 냅니다: 메시가 유동에 비해 너무 거치므로 더 고운 메시로 다시 풀어 비교해야
합니다. 이 한계는 측정 전에 정했습니다. 1.6 mm의 3D 예제(0.232)는 이 경고를 받고, 2D 예제(2.2e-3)와 자기 크기 0.4 mm의
3D 예제(5.25e-3)는 받지 않습니다.
`W-TEMPERATURE-OUTSIDE-DATA`(`mesh.element_size`에서)는 열 흡수원이 없는데 온도가 모든 지정·주변 온도보다 범위의 1 % 넘게 낮거나, 열원이
없는데 그만큼 높을 때 냅니다. 메시가 얇은 층을 풀지 못한다는 뜻입니다. 1 mm의 2D 예제(입구 300 K에 299.84 K)와 자기 크기의 3D
예제(299.11 K)는 이 경고를 받습니다. 3D 예제는 경고의 예로 그대로 둡니다. 0.3 mm로 하면 온도가 298.64 K까지 내려가므로, 조금 촘촘한
메시로는 없어지지 않습니다. 자기 크기의 2D 예제는 받지 않습니다. 엔진의 [한계](../galerkin/conjugate_heat.md#한계)를 보십시오.
저울의 크기에는 흐름이 경계로 나르는 엔탈피의 1e-9라는 바닥이 있습니다(요약의 `rounding_floor`). 열원이 없어 물이 어디서나 한
온도이면 모든 항이 반올림뿐이며, 2026-12-25까지는 상대 수지 1.0으로 경고가 났습니다.

### 벽 옆 입구의 압력 강하

지정 속도는 입구가 벽과 만나는 곳에서 불연속이고, 그곳의 압력은 모서리까지의 거리 r에 반비례합니다. 벽과 직각이고 벽을 따라
속도가 U만큼 뛰면 2.1409 μU/r입니다. 그래서 입구의 평균 압력과 `pressure_drop`은 요소 크기의 로그에 따라 커집니다. 간격이 H인 두 벽
사이에서는 메시를 반으로 줄일 때마다 2.968 μU/H가 더해지고 그 합에는 한계가 없으므로, 메시를 줄여도 값이 정해지지 않습니다.
평평한 벽 가운데의 입구에서는 2.1409 대신 2/π = 0.6366입니다.

`slow_flow_change_per_halving`은 문서의 속도와 각도로 구한 이 변화입니다. 느린 유동의 값이며, `cell_reynolds_number`(모서리에
닿은 입구 변의 길이 h로 구한 U h/ν)가 1쯤을 넘으면 실제 변화보다 작습니다. 이 변화에 관성을 고려한 1 + U h/(8ν)를 곱한 값
(`flow.stokes*`에는 곱하지 않음)이 압력 강하의 2 %를 넘으면 `W-PRESSURE-DROP-MESH`가 `physics.<n>.flow.prescribed_velocity`에 붙습니다. 입구에서
떨어진 곳의 압력 기울기를 `fields.npz`의 `pressure`에서 구하십시오. 양 끝에 `traction`을 주어 일으킨 유동에는 한계값이 있지만, 압력은
그 값에 천천히 다가갑니다. 가로지르는 요소를 16개에서 32개로 늘려도 아직 1.1 % 바뀌었습니다.

2 × 10 mm 물 통로를 균일한 메시로 잰 값이며, 예측한 변화에 대한 비입니다(2026-12-24 등록).

| 경우 | 가로지르는 요소 | 반으로 줄일 때마다 입구 평균 압력의 변화 / 예측 |
|---|---|---|
| Stokes, 벽 둘 | 8, 16, 32, 64 | 0.980, 0.991, 0.996 |
| Stokes, 벽 하나와 움직이는 덮개 | 8, 16, 32, 64 | 0.980, 0.991, 0.996 |
| Stokes, 30°로 올라가는 벽 | 12, 24, 48 | 0.973, 0.988 |
| Re 100 | 8, 16, 32, 64 | 1.56, 1.15, 1.03 |
| Stokes, 3D 2 × 2 mm 덕트 | 4, 8, 10 | 0.80, 0.98 |

메시 생성기가 모든 변을 정확히 반으로 줄이지는 않으므로, 문서 하나를 한 번씩 줄인 변화는 이 값 둘레로 흩어집니다(첫 경우에
1.5, 0.5, 1.5배).

`fields.npz`에는 영역 메시, `temperature`, 요소마다 `heat_flux`와 `cell_peclet_number`, 그리고 부분 메시 위의 유동이
있습니다: `flow_triangles`(2D) 또는 `flow_tetrahedra`(3D), `flow_edges`, `flow_node_to_node`(유동 절점마다 영역
메시에서의 번호이므로 좌표는 `node_coordinates[flow_node_to_node]`), `velocity`(유동 절점, 그다음 변 중점),
`pressure`(유동 절점). `simcase.solve_conjugate_heat3d(doc, mesh)`는 있는 메시에서 3D 문서를 풀고,
`simcase.check_conjugate_heat3d(doc, mesh)`는 풀이 전에 `run`처럼 거부합니다.

## 검증

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

**경계면 계수와 데이터 밖의 온도(`tests/simcase/test_conjugate_heat_to_stress.py`, 코드 전 2026-12-24에 등록).** 단열
입구 구간 5 D_h 뒤에 얇은 띠로 가열하는 층류 수로(Pe 100, Re 14)를 같은 문제의 독립 유한차분 풀이에 견줍니다.
k_s t_s / (k_f D_h) = 0.01(가열 100 D_h, 기준의 끝 국소 Nu 5.384, 균일 열유속 5.385)에서 bulk mean 기준 Nu_Dh는 5.4290(기준
5.4292), 입구 기준은 0.84446(0.84446)입니다. 1e5(가열 20 D_h, 국소 4.867, 등온 벽 4.861)에서는 3.8668(3.8674)과
2.1805(2.1807)입니다. h A (T_w − T_ref) = Q는 2D와 3D에서 1e-12 안입니다. 미리 정한 사례 가운데 P1, 안정화 없음, 유입 20배의
2D 예제는 경고하고(범위의 35 %) 열유속 극한 수로는 경고하지 않습니다(6e-8). 3D 예제는 위와 같이 제 크기에서 경고합니다
(0.77 K, 4.4 %).

`tests/simcase/test_conjugate_heat.py`와 `tests/simcase/test_studio_conjugate3d.py`가 구현 전(2026-12-22)에 등록한
검사를 담습니다. 닫힌 해는 두께 t인 고체 층 위 높이 H의 평면 Couette 유동이며, 유체는 고체 바닥의 열유속 q로
데워지고 위쪽 단열 벽을 따라 나갑니다: T = A x + f(y) + C, A = 2q/(ρc U H), 유체에서 f = q y³/(3 k_f H²) − q y/k_f,
고체에서 기울기 −q/k_s(L = 60 mm, H = 2 mm, t = 1 mm, U = 1 mm/s, k_f = 0.6, k_s = 2 W/(m K), ρc = 4.18e6 J/(m³ K),
q = 2000 W/m²; Couette 유동은 양 끝 표면력 ∓μU/H로 움직입니다). 오차는 0.4 L ≤ x ≤ 0.6 L인 절점에서 C를 맞춘 뒤의
가장 큰 차이를 f의 폭으로 나눈 값입니다. Linux, 2026-12-22 측정:

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| K1 | 유체 부분 메시의 유동 풀이 다음 테스트가 만든 인수로 부른 `solve_conjugate_heat[_3d]`와 `run` 비교; 2D와 3D, P1과 P2 | 온도, 속도, 압력의 SHA-256 동일 | 4개 중 4개 동일 |
| K2 | 2D 닫힌 해, 비정렬 h = 1, 0.5, 0.25 mm(H/2, H/4, H/8) | P2(SUPG와 none)는 H/8에서 ≤ 1e-3, 마지막 쌍의 관측 차수 ≥ 1.8; P1은 보고 | P2 SUPG 6.64e-4, 1.93e-4, 2.55e-5(차수 1.78, 2.92); P2 none 8.42e-4, 1.64e-4, 2.22e-5(2.36, 2.88); Navier–Stokes는 Stokes와 같음. P1 SUPG 1.27e-2, 7.85e-3, 2.42e-3(0.69, 1.70); P1 none 1.31e-2, 5.44e-3, 1.70e-3(1.27, 1.68) |
| K3 | z 방향 층 위 3D 닫힌 해, h = 1.5, 0.75, 0.375 mm(아래 참고) | P2 SUPG는 가장 고운 메시에서 ≤ 3e-3, 마지막 쌍의 차수 ≥ 1.5; P1은 보고 | P2 3.39e-3, 7.83e-4, 1.29e-4(차수 2.12, 2.61; 가장 고운 메시 111 s). P1 3.78e-2, 1.68e-2, 5.16e-3 |
| K4 | 엔진의 두 열률 항등식, K1–K3과 예제의 모든 실행 | 절댓값 합의 ≤ 1e-10 | ≤ 2.1e-13 |
| K4 | `relative_energy_balance`, 닫힌 해(2D 1, 0.5, 0.25 mm; 3D 1.5, 0.75 mm), P1과 P2 | P1 ≤ 1e-6; P2는 가장 고운 메시에서 ≤ 1e-3 | ≤ 6.3e-14 |
| K4 | `relative_energy_balance`, 2D 예제 0.125 mm(P2) | ≤ 1e-3 | 1.10e-4 |
| K4 | `relative_energy_balance`, 3D 예제 0.4 mm(P2), 등록한 단계 중 가장 고운 것 | ≤ 1e-3 | 5.25e-3: 등록했으나 미충족 |
| K5 | 2D 예제 0.5, 0.25, 0.125 mm: 출구 혼합 평균 온도 상승 | 연속한 차이가 비 ≥ 2로 줄어듦 | 0.4896, 0.4796, 0.4784 K(비 8.63) |
| K5 | 2D 예제 0.5, 0.25, 0.125 mm: 칩의 최고 온도 상승 | 비 ≥ 2 | 4.6143, 4.6176, 4.6247 K(비 0.47): 입구가 지정한 유량을 나르게 된 뒤로 등록했으나 미충족(아래 참고) |
| K5 | 3D 예제 1.6, 0.8, 0.4 mm, 같은 두 값 | 비 ≥ 2 | 상승 16.161, 14.812, 16.830 K(비 0.67); 혼합 평균 2.766, 2.022, 1.585 K(비 1.70): 등록했으나 미충족 |
| K6 | 거부: 한계를 넘는 키 하나하나, 유체의 팽창 계수, 온도 표, 온도 없는 입구, 유체나 ρc 없음, 축대칭 구성 요소, plots, 온도 한계를 넘는 3D 메시 | 코드와 경로 | 모두 |
| K6 | 경고: `W-CELL-PECLET-UNSTABILIZED`, `W-CELL-PECLET-P1-SUPG`, `W-BACKFLOW-TEMPERATURE` | 경우가 요구하는 곳에서 나고 예제에서는 나지 않음 | 셋 모두; 역류 몫은 유입의 0.3–0.7 |
| K7 | 주입: (b) 경계면이 벽이 아님; (c) 모서리 나눔 생략; (d) 입구와 출구를 바꾼 압력 강하; (e) 고체의 열원을 유체로 옮김 | K1–K6이 잡음 | (b) 미끄럼 없음으로 거부; (c) 거부(`E-CONTRACT`); (d) 독립 압력 강하와 다름; (e) 칩의 수지 0.957 대 1.2e-12 |
| K7 | 주입 (a): 유체의 ρc를 고체에 줌 | K1–K6이 잡음 | 잡지 못함: 고체에서 ρc는 u = 0에 곱해지므로 온도가 비트 단위로 같습니다. 등록했으나 미충족 |
| Studio | Studio 3D 경로로 3D 예제 0.8 mm | 모든 배열의 SHA-256이 보관한 메시에서의 `solve_conjugate_heat3d`, `simcase.run`과 같음; 기록이 직접 기록과 같음; numpy와 비교한 표면 장 상대 ≤ 1e-6 | 배열 12개 중 12개 동일; 기록 같음; 4.8e-8과 2.9e-8 |
| 예제 | 이 기계(4코어)에서 각각 | ≤ 2분 | 2D 5.5 s, 3D 48.6 s; 3D 예제는 Studio에서 열리고 실행됨(37 s, 두 장 모두 그림) |

등록과 달라진 점(발견한 대로 기록):

- K3은 1.5, 0.75, 0.375 mm를 썼습니다: H/8 = 0.25 mm는 유동 미지수가 496,701개로 유동 종류의 한계 300,000개를
  넘고, 0.375 mm가 그 아래에서 가장 고운 반감 단계입니다.
- 등록은 유체의 팽창 키를 `thermal_expansion_coefficient`라고 적었습니다. 재료 레지스트리의 키는
  `linear_expansion_coefficient`이고, 유체는 이것으로 거부합니다(등록 뒤에 고침).
- 2D 예제 테스트는 혼합 평균 온도를 출구 열유속의 ρc 가중 손 계산과도 비교합니다. 둘은 상대 에너지 수지의 두 배
  안에서 맞으며, 이 허용차는 측정 뒤에 정했습니다(사후).

사후 확인(3D 예제가 K5와 K4를 놓친 뒤): 같은 예제를 0.8, 0.4, 0.2 mm로(0.2 mm에서 사면체 31,281개, 18분). 블록의
상승은 14.812, 16.830, 17.207 K(비 5.36), 혼합 평균 상승은 2.022, 1.585, 1.510 K(비 5.85)이므로, 가장 거친 단계가
덕트를 풀면 예제는 수렴합니다. 0.2 mm의 `relative_energy_balance`는 2.23e-3으로 여전히 1e-3보다 큽니다(열률 항등식
1.7e-12). 이 실행은 위의 등록 판정을 바꾸지 않습니다.

2D 예제의 칩 상승은 입구가 벽 옆 요소에서 유량의 일부를 잃던 때에는 K5를 충족했습니다(4.6786, 4.6493, 4.6405 K, 비 3.31).
그 손실은 0.5 mm에서 4.2 %이고 h와 함께 절반씩 줄어드는 1차 오차여서 차이를 정했습니다. 이제 입구는 2D 유동 종류처럼 모든
메시에서 지정한 유량을 나르고, 출구의 상승은 극한에 훨씬 가깝습니다. 칩 상승에 남은 오차는 작지만 0.5 mm에서는 아직 점근
범위에 있지 않습니다. 0.0625 mm(사후)에서 4.6289 K이므로 0.25 mm 값은 그 0.3 % 안입니다. 마지막 두 차이 0.0071과
0.0042 K의 비는 1.68입니다.

그 밖의 K4, K5, K7(a) 항목이 실패한 이유와 그 뒤: 1.6 mm 단계는 2 mm 덕트를 가로질러 요소가 둘도 안 되어 유동에
너무 거칠고, P2 수지는 h와 함께 천천히 줄어드는 유동의 이산 발산을 따릅니다. 3D 결과는 에너지 수지와 더 고운 두 번째
메시로 판단하세요. 이 종류는 ρc를 유체 영역에서만 읽고 고체에서 u = 0이므로 주입 (a)는 검사가 볼 수 있는 것을 아무것도
바꾸지 않으며, 그것을 위한 검사는 더하지 않습니다.

## 열응력으로 이어 가기

3D에서는 다중물리 문서가 결합 하나로 고체의 풀린 온도를 `mechanics.thermoelastic3d` 항목에 넘깁니다:
[유체가 식히는 부품](multiphysics_document.md#유체가-식히는-부품). 구조는 이 메시의 고체 부분입니다. 둘째
결합은 [유체의 힘](multiphysics_document.md#유체가-부품을-미는-힘), 곧 압력과 마찰을 넘깁니다. 열원 자신도 `electric.steady3d` 항목이 도체에서 푼 전류의 열일 수 있습니다:
[전류로 뜨거워지고 유체가 식히는 부품](multiphysics_document.md#전류로-뜨거워지고-유체가-식히는-부품). 도체의 온도는 그 전류의
[전도도](multiphysics_document.md#전도도가-온도를-따르는-식힌-도체)로 되돌릴 수 있습니다.

다른 길이 둘 있습니다. 요약의 `interface_by_solid`가 열전달 계수와 그 기준 온도를 주므로, 같은 가열 길이와 흐름이면
[`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)의 `convection`으로 쓸 수 있습니다. Python에서는 결합이 하는 것처럼
고체의 풀린 온도를 탄성 풀이에 바로 넘깁니다.

```python
import numpy as np
from galerkin.conjugate_heat3d import region_submesh_3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

r = simcase.run(doc)                                   # thermal.conjugate3d 문서
block = list(r.mesh.region_names).index("block")
kept = np.unique(np.asarray(r.mesh.tets)[np.asarray(r.mesh.regions) == block])
solid = region_submesh_3d(r.mesh, ["block"])           # 절점은 r.mesh.nodes[kept]
stress = solve_thermoelasticity_3d(solid, temperature=np.asarray(r.heat.temperature)[kept],
                                   stress_free_temperature=300.0, linear_expansion_coefficient=17e-6,
                                   youngs_modulus=110e9, poisson_ratio=0.34, prescribed_displacement=supports)
```

2D에서는 `thermal.conjugate2d`가 고체의 온도를 같은 방식으로 `mechanics.thermoelastic2d`에 줍니다. 힘과 전류는 없습니다.
[2D의 식힌 부품](multiphysics_document.md#2d의-식힌-부품)을 보십시오. Python에서는 `galerkin.conjugate_heat.region_submesh`와
`galerkin.thermoelasticity.solve_thermoelasticity`입니다.

이어지지 않는 것: `thermal.transient_conjugate2d`는 다중물리 문서에 들어가지 않습니다.

## 한계

- **모서리나 꼭짓점으로만 닿은 고체**가 넘기는 열은 메시에 따라 다릅니다. `thermal.conjugate3d`는 `W-CONTACT-WITHOUT-AREA`로 [알리고](thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체), 2D 문서는 알리지 않습니다.
- 일정한 물성, 층류, 부력 없음, 정상, 한 방향: 유동은 온도를 보지 않습니다.
- 2D 예제의 칩 상승은 메시를 절반으로 줄일 때마다 0.15 % 바뀌며 등록한 비를 보이지 않습니다(K5).
- 3D 예제는 등록한 단계에서 수렴하지 않고(K5) 0.4 mm에서 에너지 수지가 5.25e-3입니다(K4). 1.6 mm 요소는 2 mm 덕트의
  유동을 풀기에 너무 거칠고, 수지는 P2 유동의 이산 발산을 따릅니다. 3D 결과는 수지와 두 번째 메시로 판단하세요.
- 고체에서 유체의 ρc는 영향이 없으므로(K7a) 고체에 유체의 열용량을 준 것을 잡는 검사는 없습니다. 이 종류는 ρc를
  유체 영역에서만 읽습니다.
- `W-LAMINAR-LIMIT`는 유체 전체가 직사각형 하나일 때만 읽습니다. 채널이 둘인 방열판이나 꺾인 채널은 여기서도
  `thermal.transient_conjugate2d`에서도 한 채널의 수력 직경으로 레이놀즈 수가 5000이어도 `duct_flow`도 경고도 없습니다.
  30 × 9 mm의 물을 20 mm 핀으로 4 mm 채널 둘로 나누어 0.625 m/s로 흘린 것과, 90° 꺾인 5 mm 채널에 0.5 m/s로 흘린 것이
  두 종류 모두에서 조용했습니다(`flow.stokes2d`). 그런 유체의 레이놀즈 수는 직접 판단하세요. 3D에서도 마찬가지로
  유체 전체가 원형이나 직사각형 덕트 하나여야 합니다.
- 3D 메시는 온도 미지수 300,000개와 유동 종류의 유동 미지수 한계 300,000개로 제한됩니다.
- Studio의 3D 페이지는 3D 문서를 보여 주고 실행하지만 키는 고치지 않습니다. Studio의 2D 물리 화면은 2D 문서의 값(모양은
  아님)을 고치고 실행하며, 메시는 삼각형 20,000개까지입니다.
