# 실행에 경고가 나왔을 때

[English](../../../../guide/warnings.md) | **한국어**

[문서 홈](../index.md)

경고는 실행이 끝났지만 그 안의 어떤 수가 틀렸을 수 있다는 뜻입니다. 이 쪽은 다음에 할 일을 알려 줍니다.
[코드 찾기](#코드-찾기)에 모든 경고 코드와 고치는 법이 있습니다.

## 1. 세 부분을 읽기

경고에는 **코드**, 문서 안의 **자리**, **문장**이 있습니다. 아래는 왼쪽을 고정하고 오른쪽을 옆으로 민 판에서 나온 경고입니다.

```text
warnings raised by the run:
warning W-P1-LOCKING at mesh.subdivision_count
  the stress jumps between neighbouring linear triangles are large: they are too stiff for this load. Deflections come out
  about 18 % too small, [...] Use second-order triangles in Python (galerkin, element_order=2), or a smaller element size,
  at least 10 cells through a wall that bends
```

- 코드는 `W`로 시작합니다. `I`로 시작하면 알림이고, `E`로 시작하면 실행이 멈춥니다.
- 자리는 바꿀 키입니다. 여기서는 `mesh.subdivision_count`입니다.
- 문장에는 이 실행에서 나온 크기가 들어 있습니다. 이 쪽과 다르면 문장을 따르세요. 위 문장은 선형 삼각형이 이 하중에 너무 뻣뻣해서
  처짐이 약 18 % 작게 나온다고 말합니다.

같은 목록이 `summary.json`의 `diagnostics`에 있고, Studio의 대부분 화면에서는 결과 위에 나옵니다.

## 2. 하나만 바꾸고 비교하기

1. 문장이 말하는 것만 바꿉니다.
2. 새 폴더에 다시 실행합니다.
3. 경고가 없어졌는지만 보지 말고, 필요한 수를 비교합니다.

경고가 없다고 결과가 맞는 것은 아닙니다. 검사는 저마다 한 가지 오류만 찾고, 대부분 어느 크기까지는 말하지 않습니다. 실린 문서로
돌린 다섯 가지 예입니다.

| 경고 | 실행한 것 | 경고가 났을 때 | 바꾼 뒤 |
|---|---|---|---|
| `W-P1-LOCKING` | `elastic_plate.json`, 왼쪽 고정, 오른쪽 `traction`을 `["0 MPa", "1 MPa"]`로 | 20 × 4칸: 처짐 42.7 µm | 60 × 12: 50.7 µm, 경고 없음. 160 × 32: 51.8 µm |
| `W-TIME-STEP` | `transient_thermal_boundary.json`을 80 s 한 걸음으로 | 식는 쪽 373.1 K | 실린 대로 5 s 간격: 370.5 K |
| `W-SKIN-DEPTH` | `eddy_current_busbar_pair.json`을 100 kHz로 | 요소 0.5 mm: 손실 9.42 mW/m | 두 막대의 `element_size` 0.1 mm: 8.71 mW/m, 0.05 mm: 8.66 mW/m |
| `W-PEAK-UNBOUNDED` | `elastic_plate.json`, 왼쪽 고정, `results`에 `"mesh_check": true` | 최대 응력 1.083 MPa | 칸을 두 배로: 1.181 MPa, 계속 커짐 |
| `W-CONTACT-LARGE-SLIDING` | `sliding_cylinder_on_block.json`(2 mm 미끄러짐)을 `"sliding": "small"`로 | 접촉 위치 −0.05 mm, 최대 압력 5.49 MPa | 실린 대로 `"large"`: 접촉 위치 1.95 mm, 5.50 MPa |

첫 줄에서 60 × 12이면 경고가 없어지지만 처짐은 아직 160 × 32보다 2 % 작습니다. 그러니 경고가 없어도 두 메시를 비교하세요. `W-PEAK-UNBOUNDED`는
어떤 메시로도 해결되지 않습니다. 모서리에서 정한 거리만큼 떨어진 곳의 응력을 읽으세요. 마지막 줄은 수가 맞아 보여도 경고를 읽어야
하는 까닭입니다. 압력은 같은데 접촉이 제자리에서 2 mm 벗어나 있습니다.

## 3. 판단한 경고를 받아들이기

경고가 맞지만 지금 목적에는 문제가 없을 때가 있습니다. 그때는 코드와 이유를 문서에 적습니다. 이유는 결과와 함께 저장되어 읽는
사람도 판단할 수 있습니다.

| 무엇에 대한 경고인가 | `accept`를 쓰는 곳 |
|---|---|
| 실행: 메시, 시간 간격, 풀이, 결과 | 물리 항목 안 |
| 값 하나의 크기(`W-MAGNITUDE`) | 그 값 옆 |
| 형상(`W-GEOMETRY-SCALE` 등 `geometry`에 나는 것) | `geometry` 블록이나 그 component 안 |

```json
"physics": {"plate": {
  "type": "mechanics.elasticity2d",
  "accept": {"W-P1-LOCKING": "only the direction of the deflection is used"}
}}
```

```json
"volumetric_heat_capacity": {"value": "4 J/(m^3 K)", "accept": {"W-MAGNITUDE": "manufactured solution"}}
```

- **다음 실행에도 적용됩니다.** 물리 항목의 `accept`는 그 항목에서 나는 같은 코드의 경고를 모두 덮습니다. 모델을 바꾸면 지우세요.
- **자리가 틀리면 경고가 그대로 남습니다.** 이때 `I-ACCEPT-UNUSED` 알림이 맞는 자리를 알려 줍니다.
- **스크립트는 경고에서 멈출 수 있습니다.** 아무도 받아들이지 않은 경고가 실행 중에 나면 `simcase run --strict`는 결과를 쓰고 종료 코드
  3으로 끝납니다. 풀기 전부터 문서에 그런 경고가 있으면 아무것도 실행하지 않습니다.

전체 규칙은 [진단](../packages/simcase/document_format.md#진단)에 있습니다. `W-ENGINE`의 규칙도 거기 있습니다.

**받아들여도 되는 때**

- 더 고운 메시나 더 짧은 시간 간격으로 한 번 더 돌렸더니, 목적에 비추어 같은 수가 나왔을 때. 그 수를 이유에 적으세요.
- 경고가 말하는 수를 쓰지 않을 때. 예를 들어 온도만 필요한데 처짐에 대한 경고가 난 경우입니다.

**받아들이면 안 되는 때**

- 그 수로 결정을 내리는데 두 번째 실행과 비교하지 않았을 때.
- 답이 내 모델의 답이 아닐 때: `W-FORCE-BALANCE`, `W-ENERGY-BALANCE`, `W-CONTACT-MISSED`, 그리고 필요한 부분이 빠진 `W-PIECE-DROPPED`.
  아래 목록의 할 일을 따르세요.
- `W-PEAK-UNBOUNDED`의 최대 응력을 인용하려 할 때. 그 결과의 나머지는 써도 됩니다.

## 코드 찾기

이 쪽에서 코드를 검색하세요. 둘째 열은 등록부의 문장 그대로입니다. 셋째 열은 먼저 할 일입니다. 실행이 낸 문장이 더 정확합니다.
마지막 열은 그 검사와 한계를 설명하는 절로 갑니다.

### 입력값과 형상

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-MAGNITUDE` | 값이 물리량의 타당 범위를 벗어남. | 단위와 자릿수를 확인하세요. 맞는 값이면 그 값 옆에서 받아들이세요 | [document_format › 값의 형태](../packages/simcase/document_format.md#값의-형태) |
| `W-CELSIUS-AS-KELVIN` | K로 쓴 온도가 섭씨 값처럼 보임. | 온도를 `degC`로 적거나, 정말 그렇게 찬지 확인하세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-GAUGE-ATMOSPHERIC` | 게이지 압력이 대기압에 가까움. | 주변보다 높은 만큼의 압력을 적으세요. 하중으로 적은 101 kPa는 대개 절대 압력입니다 | [mechanics2d › 재료 영역과 이름 있는 경계](../packages/simcase/mechanics2d.md#재료-영역과-이름-있는-경계) |
| `W-GEOMETRY-SCALE` | 형상 축척이 이상해 보임. | `length_unit`을 확인하세요. 밀리미터를 미터로 적는 일이 흔합니다 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-DEPTH-RATIO` | 깊이와 면내 크기의 비가 흔한 범위를 벗어남. | `depth`의 단위를 확인하세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-CAVITY-SCALE` | 공진기 크기와 주파수가 맞지 않음. | `length_unit`과 목표 주파수를 확인하세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-LENGTH-SCALE` | 상장 길이 척도가 몸체의 작은 쪽 길이의 4분의 1을 넘음. 손상 띠가 그 길이를 가로질러 들어가지 않고, 그 길이를 가로지르는 균열은 인성의 일부만 지님. | `length_scale`의 단위를 확인하세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-STRENGTH-LOW` | 층 강도가 층의 탄성계수에 비해 지나치게 작음. Pa 대신 MPa로 적었을 수 있음. | 강도를 Pa 자리에 MPa 값으로 적지 않았는지 확인하세요 | [mechanics_laminate › 결과](../packages/simcase/mechanics_laminate.md#결과) |
| `W-DEGENERATE` | 1e25 m^-3 이상의 도핑. 300 K 근처의 실리콘에서 Boltzmann 통계가 맞지 않는 범위. | 이 도핑에서는 모델이 맞지 않습니다. 그 영역 자체의 성질에는 결과를 쓰지 마세요 | [semiconductor2d › 물리 키](../packages/simcase/semiconductor2d.md#물리-키) |
| `W-PM-ROUNDING` | 형상 값이 pm 격자로 1e-3 pm 이상 옮겨짐. | 옮겨진 값을 원래 값과 비교하세요. 문서는 길이를 피코미터 정수 격자에 저장합니다 | [geometry_reader › 문서 안에서](../packages/simcase/geometry_reader.md#문서-안에서) |
| `W-SHAPE-DROPPED` | 가는 조각 형상을 메시 전에 버림. | 얇은 조각을 도면에서 지우거나, 메시를 만들 수 있을 만큼 두껍게 하세요 | [geometry_engine › meshine 넘기기](../packages/simcase/geometry_engine.md#meshine-넘기기) |
| `W-PIECE-DROPPED` | 가는 조각 한도보다 작은 조각을 메시에서 뺌. | 메시 그림에서 빠진 조각이 중요하지 않은지 확인하세요. 중요하면 그 조각을 잘라 낸 도형을 고치세요 | [geometry_engine › meshine 넘기기](../packages/simcase/geometry_engine.md#meshine-넘기기) |
| `W-MESH-ASPECT` | 육면체 격자의 셀이 두께에 비해 지나치게 긺. 형상의 두 면이 거의 겹침. | 겹치려고 한 두 면에 같은 좌표를 주세요 | [mechanics_elasticity3d › 육면체](../packages/simcase/mechanics_elasticity3d.md#육면체) |
| `W-NODE-ON-MEMBER` | 골조 절점이 끝점이 아닌 부재 위에 놓임: 부재는 그 절점과 이어지지 않음. | 이어져 있어야 하면 부재를 그 절점에서 끝내고 거기서 새 부재를 시작하세요 | [frame3d › 물리 항목](../packages/simcase/frame3d.md#물리-항목) |
| `W-MESHER-MISSING` | 3D 구성 요소의 메시에 필요한 meshloom이 설치되어 있지 않음. | 3D 문서를 돌리기 전에 `meshloom`을 설치하세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-MESH-INPUT-UNUSED` | 문서에 효과가 없는 메시 입력이 있음: 읽는 물리가 없는 mesh.grading, 또는 선분이나 메시하는 영역과 닿지 않는 빈 곳의 element_size. | 그 키를 지우세요. 메시를 잘게 하려면 `mesh.controls`나 더 작은 `element_size`를 쓰세요. 이 경고는 받아들일 수 없습니다 | [thermal_regions2d › 입력](../packages/simcase/thermal_regions2d.md#입력) |
| `W-NO-EFFECT` | 지지나 지정 온도가 닿는 절점을 모두 잡고 있어, 축소 모델의 어떤 입력이 아무것도 바꾸지 못하거나 어떤 출력이 변할 수 없음. | 입력이나 출력을 움직이거나 온도가 변할 수 있는 점으로 옮기세요 | [state_space3d › 진동하는 부품](../packages/simcase/state_space3d.md#진동하는-부품) |
| `W-SELECTION-VOID` | 영역과 바깥 사이의 선택이 빈 곳에 닿은 영역의 바깥 면을 빼놓음. | 메시지가 준 선택식을 쓰거나, A가 다른 영역에 닿지 않으면 `{"of": A}`로 적으세요 | [geometry_document › 선택자 규칙(동결)](../packages/simcase/geometry_document.md#선택자-규칙동결) |
| `W-MESH-UNJOINED` | 메시 파일의 물체들이 맞닿아 있지만 절점을 함께 쓰지 않음(문서가 의도한 것이라고 밝힘): 그 사이로 아무것도 전달되지 않음. | 붙어 있어야 하는 물체라면 절점을 공유하도록 메시를 다시 내보내고 `"unjoined": "intended"`를 지우세요 | [mesh_file › 맞닿거나 겹친 물체](../packages/simcase/mesh_file.md#맞닿거나-겹친-물체) |
| `W-FIT-REPEATED-ROWS` | 같은 모델의 두 곡선에 결과, 값, 단위, sigma가 같은 행이 있음: 복사가 아니라 반복 측정인지 확인할 것. | 복사된 줄을 지우세요. 되풀이한 측정이면 경고를 받아들이세요 | [fit › 여러 곡선](../packages/simcase/fit.md#여러-곡선) |
| `W-MATERIAL-PAIR` | 균질한 보통 재료에는 없는 물성의 조합이며, 하나의 단위가 틀렸을 수 있음. | 이름이 나온 값의 단위를 확인하세요. 어떤 값이어야 하는지 메시지에 있습니다 | [document_format › 함께 있을 수 없는 물성](../packages/simcase/document_format.md#함께-있을-수-없는-물성) |
| `W-GEOMETRY-GAP` | 2D 부품의 두 형상 사이에 부품에 비해 아주 가는 틈이 있음: 메시가 매우 많은 삼각형으로 틈을 따라감. | 두 변을 맞붙이세요. 대개 치수 하나를 반올림해서 생깁니다 | [thermal_regions2d › 메시와 풀이](../packages/simcase/thermal_regions2d.md#메시와-풀이) |
| `W-TOP-IS-A-SIDE` | 층을 쌓은 형상에서 top과 bottom은 y 방향의 옆면임. 윗면과 아랫면은 z1과 z0. | 윗면은 `z1`, 아랫면은 `z0`으로 적으세요. 옆면을 뜻했다면 경고를 받아들이세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-REGION-COVERED` | 도메인보다 큰 모양이 도메인을 모두 덮어, 배경이나 앞선 모양이 모델에 남지 않음. | 도형의 크기와 위치, 도형을 적은 순서를 확인하세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |

### 메시가 너무 거침

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-P1-LOCKING` | 큰 등적 소성 흐름, 굽힘, 거의 비압축성인 재료에서 선형 삼각형이나 사면체가 잠김. 결과가 크게 지나치게 뻣뻣할 수 있음. | 종류가 받으면 `element_order` 2를 쓰고, 아니면 요소를 줄이세요. 굽는 벽에는 두께 방향으로 10개 이상 넣으세요 | [plastic_locking › 문서에서](../packages/galerkin/plastic_locking.md#문서에서) |
| `W-P2-THIN-PLATE` | 얇은 판에 비해 10절점 사면체가 너무 김. 결과가 지나치게 뻣뻣할 수 있음. | 메시지에 있는 `element_size`를 쓰거나, 그 부품을 판이나 쉘로 푸세요 | [mechanics_elasticity3d › 굽힘에 요소가 모자랄 때의 경고](../packages/simcase/mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고) |
| `W-CELL-MEAN-STRESS` | 굽는 물체의 두께에 육면체가 적음. 셀 평균으로 저장한 응력에는 굽힘 응력의 일부가 빠짐. | 최대 응력을 읽기 전에 두께 방향의 셀을 늘리세요 | [mechanics_elasticity3d › 육면체](../packages/simcase/mechanics_elasticity3d.md#육면체) |
| `W-MESH-CHANGE` | 두 메시 사이에서 결과가 크게 달라짐: 메시가 옳다고 확인되지 않음. | 메시지가 말하는 다음 메시로 돌리고 다시 비교하세요 | [mechanics_shell › 메시가 충분히 고운가](../packages/simcase/mechanics_shell.md#메시가-충분히-고운가) |
| `W-PEAK-UNBOUNDED` | 최대 응력이나 열유속이 정확한 값에 상한이 없는 점에 있고 메시와 함께 커짐: 인용할 수 있는 수가 아님. | 이 수를 얻으려고 메시를 줄이지 말고, 인용하지도 마세요. 모서리에 실제 둥글림을 주거나 정한 거리에서 값을 읽으세요 | [mesh_check › 최대 응력과 최대 열유속](../packages/simcase/mesh_check.md#최대-응력과-최대-열유속) |
| `W-MESH-SLIVERS` | 정렬된 고리로 표본화한 원통 옆면 곁의 사면체 중 가장 작은 이면각이 15도보다 작은 것이 있음(meshloom이 남김): 그 근처의 해가 덜 정확함. | 다른 `mesh.element_size`를 써 보세요. 원통 축을 따라 움직이는 것이 없으면 기본 고리를 쓰세요 | [em_moving_conductor3d › 키](../packages/simcase/em_moving_conductor3d.md#키) |
| `W-CONVECTION-CORNER` | 고정 온도 옆의 대류에 비해 요소가 너무 거칠어 열이 너무 많이 나감. | 메시지가 말하는 모서리에 메시지가 준 요소 크기를 쓰세요 | [thermal_regions2d › 고정 온도 옆의 대류](../packages/simcase/thermal_regions2d.md#고정-온도-옆의-대류) |
| `W-CONTACT-WITHOUT-AREA` | 두 도체, 3D에서 열을 나르는 두 물체, 또는 하나의 두 부분이 변이나 점으로만 닿음: 접촉에 넓이가 없어 요소가 거기로 흘려 보내는 전류나 열이 메시에 따라 달라짐. | 거기서 둘이 겹치거나 면을 나누게 그리거나, 사이에 틈이나 절연체를 두세요. 그 실행의 전류와 일률, 또는 온도는 쓰지 마세요. 메시지가 전류의 작은 몫을 말하면 전류와 일률은 그 몫보다 더 벗어나지 않습니다 | [electric_steady3d › 변이나 점으로만 닿은 도체](../packages/simcase/electric_steady3d.md#변이나-점으로만-닿은-도체) |
| `W-CONDUCTIVITY-RESOLUTION` | 요소는 평균 온도의 전도도를 쓰는데 온도에 따른 전도도가 요소 하나 안에서 너무 많이 바뀜: 열량이나 전류가 몇 % 이상, 때로는 훨씬 크게 틀릴 수 있음. | 메시지가 말하는 영역의 요소를 줄이세요 | [thermal_conductivity_table › 급히 바뀌는 표](../packages/simcase/thermal_conductivity_table.md#급히-바뀌는-표) |
| `W-CURRENT-RESOLUTION` | 정상 전류의 저항이 어림으로 약 2 % 넘게 틀림: 모서리, 좁은 목, 단자 끝에서 전류가 요소가 따라가지 못할 만큼 급하게 꺾이거나 몰림. | 메시지가 말하는 자리의 요소를 거기 적힌 만큼 줄이세요 | [electric_steady3d › 전류에 비해 거친 메시](../packages/simcase/electric_steady3d.md#전류에-비해-거친-메시) |
| `W-THERMAL-RUNAWAY` | Joule이나 열전 문서의 전압이나 전류에 정상 상태가 없을 수 있거나, 정상 상태가 있는 가장 큰 값에 가까움: 그 위에서는 전류의 열이 냉각을 앞지름. 선형 요소의 메시는 물체에 없는 답을 줄 수 있음. 어디까지 아는지는 메시지에 있음. | 전압이나 전류를 낮추거나 냉각을 좋게 하세요. 끝이 얼마나 가까운지 보려면 더 고운 메시와 조금 낮은 전압으로 다시 실행하세요 | [electric_joule › 정상 상태가 없는 경우 (열폭주)](../packages/simcase/electric_joule.md#정상-상태가-없는-경우-열폭주) |
| `W-SOURCE-RESOLUTION` | 물체에서 생긴 열이 요소 하나 안에서 온도를 온도 폭의 1.5 % 넘게 휘게 하는데 선형 요소는 이를 담지 못함: 온도가 그만큼 틀림. | 발열층에 메시지가 준 요소 크기를 쓰세요 | [thermal_regions2d › 얇은 층에서 생기는 열](../packages/simcase/thermal_regions2d.md#얇은-층에서-생기는-열) |
| `W-HEAT-RESOLUTION` | 더 고운 풀이에서 정상 열 풀이가 움직임(2D는 삼각형마다 넷으로 나눈 메시, 3D는 같은 메시의 2차 요소): 가장 높거나 낮은 온도가 온도 폭의 2.5 %(3D는 3.5 %, 3D는 영역마다 가장 높고 낮은 온도도 그 상승에 견줌) 넘게 틀림. 열이 잘 안 통하는 얇은 층이나 판 위의 칩에서 흔함. mechanics.thermoelastic3d 실행에서는 변위와 응력이 이 온도에서 나옴. thermal.transient3d에서는 그 단계에 저장된 열을 열원으로 삼아 마지막 단계만 판정함. | 메시지의 요소 크기를 그 자리 영역에 주세요(3D는 `mesh.controls`로, `layers` 피처 하나뿐이면 `mesh.element_size`로) | [thermal_regions2d › 더 잘게 나눈 메시가 움직이는 풀이](../packages/simcase/thermal_regions2d.md#더-잘게-나눈-메시가-움직이는-풀이) |
| `W-CELLS-ACROSS` | 3D 흐름의 메시가 통로를 막거나, 가로지르는 셀이나 자유 속도 절점이 너무 적음: 그 유량이나 압력 강하가 크게 틀릴 수 있음. | `mesh.element_size`를 줄여 통로를 가로질러 3개 이상 넣으세요 | [flow3d › 한계](../packages/simcase/flow3d.md#한계) |
| `W-WAVELENGTH-MESH` | 요소가 파나 모드의 파장에 비해 너무 김: 결과가 5 % 넘게 틀릴 수 있음. | 메시지가 권하는 요소 크기나 차수를 쓰고 비교하세요 | [em_driven3d › 메시가 충분히 고운가?](../packages/simcase/em_driven3d.md#메시가-충분히-고운가) |
| `W-BOUNDARY-LAYER-MESH` | 메시가 음향 경계층이나 파장을 분해하지 못함. | 벽에 메시지가 준 요소 크기를 쓰세요. 얇은 쪽 층의 절반쯤입니다 | [acoustics_thermoviscous2d › 어떤 벽 모델을 쓸까](../packages/simcase/acoustics_thermoviscous2d.md#어떤-벽-모델을-쓸까) |
| `W-SKIN-DEPTH` | 도체 표면의 셀이 표피 깊이에 비해 너무 큼: 손실과 저항이 틀리며, 두 메시가 같은 값을 주어도 둘 다 틀릴 수 있음. | 도체에 메시지가 준 `element_size`를 쓰세요. 표피 깊이마다 요소 2개 이상입니다 | [em_eddy_current2d › 결과](../packages/simcase/em_eddy_current2d.md#결과) |
| `W-LAMINATION-THICK` | 적층 철심의 강판이 표피 깊이보다 두꺼워 손실 법칙이 맞지 않거나, 철심의 폭보다 두꺼움. | 쌓은 두께가 아니라 강판 한 장의 두께를 적으세요. 맞게 적었다면 더 얇은 강판이나 이 진동수에서 맞춘 손실 법칙을 쓰세요 | [em_eddy_current2d › 철손](../packages/simcase/em_eddy_current2d.md#철손) |
| `W-AXISYMMETRIC-FLUX` | 축대칭 자기장의 메시가 투자율이 큰 재료 옆의 자속을 나타내기에 너무 거칢. 인덕턴스, 리액턴스, 에너지가 메시지에 적힌 몫만큼 작게 나옴. | 철 옆의 요소를 메시지가 준 배수만큼 줄이세요 | [em_magnetostatics2d › 결과](../packages/simcase/em_magnetostatics2d.md#결과) |
| `W-COIL-RESOLUTION` | 메시 위 코일의 자기 모멘트가 정확값과 2 % 넘게 다름: 메시가 권선 단면을 풀지 못하며, 힘과 장이 모멘트를 따라 커지거나 작아짐. | 권선의 요소를 권선 폭보다 작게 하세요 | [em_induction_heating3d › 코일](../packages/simcase/em_induction_heating3d.md#코일) |
| `W-SECTOR-ODD-CELLS` | 기계의 섹터나 섹터 사이 틈이 홀수 칸에 걸침: 대칭인 기계에도 가짜 토크가 생김. | 메시지대로 `angular_divisions`를 두 배로 하고 `radial_divisions`도 함께 늘리세요 | [em_rotating_machine2d › 칸의 대각선](../packages/simcase/em_rotating_machine2d.md#칸의-대각선) |
| `W-DEBYE-MESH` | 반도체 영역의 가장 큰 셀 간격이 도핑의 외인성 Debye 길이를 넘거나, 풀이 뒤 반전층이나 축적층을 가로지르는 셀이 해의 운반자 밀도로 정한 국소 Debye 길이의 4분의 1을 넘음: 전위와 전류가 해상되지 않음. | 그 영역이나 층에 메시지가 준 요소 크기를 쓰세요 | [semiconductor2d › 물리 키](../packages/simcase/semiconductor2d.md#물리-키) |
| `W-RESOLUTION` | 상장 메시에 길이 척도의 절반보다 긴 삼각형이 있거나(풀이 전), 하중 단계가 그만큼 긴 손상 삼각형을 남기거나, 가장 큰 손상 구동력이 그만큼 긴 삼각형에 있음. 그곳에서는 손상 띠가 해상되지 않음. | 균열이 지날 수 있는 곳의 삼각형을 `length_scale`의 절반 이하로 하세요 | [mechanics_phase_field_fracture2d › 메시 해상도](../packages/simcase/mechanics_phase_field_fracture2d.md#메시-해상도) |
| `W-CRACK-GRID` | 모서리 균열 끝의 응력 확대 계수를 구하기에 격자가 성김. K_I이나 K_II, 그리고 J가 어긋남. | K_I과 J를 얻으려면 메시지가 준 격자를 쓰세요 | [mechanics2d › 균열에 비해 성긴 격자](../packages/simcase/mechanics2d.md#균열에-비해-성긴-격자) |
| `W-CRACK-TUBES` | 3D 균열의 응력 확대 계수가 적분 관마다 다르거나 견줄 수 없음. 또는 관이 앞면의 곡률 중심에 닿아 틀림. 메시를 촘촘히 할 것. | 균열 앞면의 요소를 줄이고 K를 다시 비교하세요 | [mechanics_crack3d › 결과](../packages/simcase/mechanics_crack3d.md#결과) |
| `W-FRAME-SUBDIVISION` | 부재의 분할이 모자라 골조의 진동수나 하중 배수가 너무 높음. | 메시지가 준 `subdivision_count`를 쓰세요 | [frame3d › 실행이 자기 답에 대해 알리는 것](../packages/simcase/frame3d.md#실행이-자기-답에-대해-알리는-것) |
| `W-COARSE-COMPRESSED-MEMBER` | 압축을 받는 보의 요소 수가 골조 엔진이 좌굴·극한 하중을 1 % 안에서 얻는 데 필요한 수보다 적음. | 압축받는 부재에 메시지가 준 `subdivision_count`를 쓰세요 | [frame_large_displacement3d › 물리 항목](../packages/simcase/frame_large_displacement3d.md#물리-항목) |
| `W-FILTER-RADIUS` | 위상 최적화의 밀도 필터가 이웃 요소에 거의 닿지 않음. | `filter_radius`를 요소 크기의 두 배 이상으로 하세요 | [mechanics_topology3d › 키](../packages/simcase/mechanics_topology3d.md#키) |
| `W-CURVED-VOLUME` | 요소가 커서 원기둥이나 구의 메시 부피가 그린 것보다 작음. | 그 원기둥이나 구에 메시지가 준 요소 크기를 쓰세요 | [geometry_engine3d › 일반 원통과 구(슬라이스 5)](../packages/simcase/geometry_engine3d.md#일반-원통과-구슬라이스-5) |
| `W-PLATE-MESH` | 판의 메시가 너무 거칠거나 칸이 너무 길어 처짐이나 모멘트가 틀림. | 메시지가 준 격자를 쓰고, 칸의 두 변을 비슷하게 하세요 | [mechanics_shell › 판: 실행할 때마다 추정](../packages/simcase/mechanics_shell.md#판-실행할-때마다-추정) |
| `W-CELL-MESH` | 주기 셀의 메시가 유효 강성이나 유효 전도도를 구하기에 성김. | 메시지가 준 요소 크기를 쓰고 유효 물성을 비교하세요 | [homogenization › 메시 경고](../packages/simcase/homogenization.md#메시-경고) |
| `W-EXPOSURE-MESH` | 노출된 면의 요소가 수분이 스며든 깊이보다 커서 흡수한 양이 크게 나옴. | 노출된 면에 메시지가 준 요소 크기를 쓰세요 | [moisture3d › 풀리지 않은 노출의 경고](../packages/simcase/moisture3d.md#풀리지-않은-노출의-경고) |
| `W-FACET-ROTATION` | 쉘의 한 점이 평평한 요소에 대해 작은 변형률 요소 이론이 다루는 것보다 많이 돎. 그곳의 메시를 촘촘하게 할 것. | 메시지에 적힌 곳의 메시를 촘촘히 하세요 | [shell_large_displacement3d › 결과](../packages/simcase/shell_large_displacement3d.md#결과) |
| `W-AVALANCHE-MESH` | 풀이 뒤, 정점 전기장에서 이온화 길이 1/alpha에 걸친 셀이 5개보다 적음: 증배가 해상되지 않음. | 최대 전계가 있는 곳의 요소를 줄이세요. 메시지에 적힌 길이에 5개 이상 넣으세요 | [semiconductor2d › 물리 키](../packages/simcase/semiconductor2d.md#물리-키) |
| `W-SHELL-MESH` | 굽은 셸의 칸이, 대개 굽은 방향으로, 너무 길어 변위나 고유 진동수나 좌굴 하중이 틀림. | 휜 방향의 셀을 늘리고 두 답을 비교하세요 | [mechanics_shell › 굽은 셸: 칸이 길면 한 번 더 풉니다](../packages/simcase/mechanics_shell.md#굽은-셸-칸이-길면-한-번-더-풉니다) |
| `W-MHD-ENTRY-MESH` | 입구 가까이에서 벽의 가열층이 메시가 나타낼 수 있는 것보다 얇음. 메시지에 믿을 수 있는 거리가 있음. | 벽에서 메시지에 적힌 셀 크기를 쓰거나, 적힌 거리보다 먼 위치의 값만 쓰세요 | [mhd_duct_heat2d › 진단](../packages/simcase/mhd_duct_heat2d.md#진단) |
| `W-EHL-FILM-GRID` | 윤활 접촉의 막에 비해 격자가 성기거나 막의 오차를 추정할 수 없음. | `node_count`를 늘리고 가장 얇은 유막을 비교하세요 | [elastohydrodynamic_contact › 진단](../packages/simcase/elastohydrodynamic_contact.md#진단) |
| `W-POROUS-MESH` | 메시가 다공성 흡음재 안의 음파를 분해하지 못함. | 다공질 영역에 메시지에 적힌 요소 크기를 쓰세요 | [acoustics_porous_regions › 경고와 거절](../packages/simcase/acoustics_porous_regions.md#경고와-거절) |
| `W-FSI-SOLID-CELLS` | 유체–구조 해석의 고체에 칸이 모자람: 실제보다 뻣뻣할 수 있음. | 고체 두께에 셀을 2개 이상 넣으세요 | [fsi2d › 메시 점검](../packages/simcase/fsi2d.md#메시-점검) |
| `W-FSI-FLUID-CELLS` | 유체–구조 해석의 유체 메시가 흐름의 빠르기에 비해 거침: 힘과 변위가 틀릴 수 있음. | 유체의 셀 크기를 반으로 줄이세요. 틈과 고체 옆부터 하세요 | [fsi2d › 메시 점검](../packages/simcase/fsi2d.md#메시-점검) |
| `W-RICHARDS-FRONT-RESOLUTION` | 주어진 수두로 불포화 흙에 들어가는 물: 젖은 흙의 깊이에 비해 요소가 높거나 걸음이 너무 적어 침투량이 5 %보다 많이 틀린 것으로 추정되며, 물 수지는 이를 드러내지 않음. | 메시지에 적힌 요소 높이와 시간 단계 수를 쓰세요 | [richards2d › 진단](../packages/simcase/richards2d.md#진단) |
| `W-SOLID-WAVELENGTH-MESH` | 고체의 요소가 전단 파장에 비해 너무 긺. | 요소를 줄이거나 `element_order` 2를 쓰세요 | [mechanics_vibroacoustic_exterior3d › 경고](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#경고) |
| `W-FLUID-WAVELENGTH-MESH` | 표면 요소가 소리의 파장에 비해 너무 긺. | 표면 요소를 음파 파장의 6분의 1 이하로 하세요 | [mechanics_vibroacoustic_exterior3d › 경고](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#경고) |
| `W-NARROW-GAP-MESH` | 마주 보는 면의 간격이 요소에 비해 너무 좁음. | 부품이 얇거나 두 물체가 가까운 곳의 요소를 줄이세요 | [mechanics_vibroacoustic_exterior3d › 경고](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#경고) |
| `W-WET-SURFACE-MESH` | 표면 메시가 둘레 유체의 힘에 비해 너무 거침. | 요소를 줄이고 옆면마다 2개 이상 넣으세요 | [mechanics_vibroacoustic_exterior3d › 경고](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#경고) |
| `W-RESPONSE-MESH` | 진동하는 고체의 응답과 소리를 내기에 메시가 거침: 메시를 줄이면 값이 달라지며, 공진 근처에서 가장 큼. | 요소를 줄여 응답을 비교하세요. 공진 가까이에서는 먼저 공진 진동수를 비교하세요 | [mechanics_vibroacoustic_exterior3d › 경고](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#경고) |
| `W-LAYER-UNRESOLVED` | 시간에 따른 전기화학 실행에서 전극의 셀이 일부 해석 시각에 sqrt(D t)보다 크고, 그때 그곳의 농도가 변한다. 확산층이 첫 셀 안에 있으므로 t* = h^2/D 이전의 전류는 메시 때문에 틀리며, 단계 배가 추정은 이를 보지 못한다. t* 이후의 전류는 메시로는 분해되지만, 시간 단계가 그곳에도 오차를 남길 수 있다. t* 이후의 전류를 읽거나 전극의 메시를 촘촘히 한다. | 전극의 셀을 줄이거나 메시지에 적힌 시각 이전의 전류를 쓰지 마세요 | [electrochemistry2d › 결과](../packages/simcase/electrochemistry2d.md#결과) |
| `W-CONDUCTOR-LOSS-MESH` | 도체 안의 전류에 비해 셀이 너무 큼. 면을 따르는 자기장 속의 얇은 판 등에서 손실이 크게 나옴. | 도체의 셀을 두께와 전류 방향 모두 줄이세요. 두께 방향만 줄이면 손실이 틀린 값에 머뭅니다 | [wave_cells › 얇은 판](../packages/galerkin/wave_cells.md#얇은-판) |
| `W-FIELD-RESOLUTION` | 전기장이나 자기장이 요소마다 크게 달라 전하, 정전 용량, 전류, 손실, 에너지, 어드미턴스나 자속 쇄교가 약 2 %보다 많이 틀림. | 전계가 센 모서리와 좁은 틈의 요소를 줄이세요. 메시지가 점이나 모서리로만 닿은 두 부분을 말하면 겹치게 그리거나 사이를 띄우세요 | [em_electrostatics3d › 경고: 거친 메시](../packages/simcase/em_electrostatics3d.md#경고-거친-메시) |
| `W-TORQUE-MESH` | 기계의 메시가 토크를 내기에 너무 거침: 같은 메시의 2차 요소가 다른 토크를 냄. | 메시지에 적힌 분할 수를 쓰세요 | [em_rotating_machine2d › 토크를 내기에 거친 메시](../packages/simcase/em_rotating_machine2d.md#토크를-내기에-거친-메시) |
| `W-EDGE-ORDER` | 장이 끝없이 커지는 날카로운 도체 모서리 곁의 1차 모서리 요소: 산란 계수가 몇 퍼센트 틀릴 수 있음. | `element_order` 2를 쓰세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-MOVING-THIN` | 움직이는 도체의 가장 얇은 방향으로 요소가 둘보다 적음: 끌림이 너무 클 수 있음(측정: 요소 하나에서 최대 +12.2 %, 둘에서 +3.6 %). | 가장 얇은 방향에 요소를 2개 이상, 되도록 3개 이상 넣고 끌림힘을 비교하세요 | [em_moving_conductor3d › 한계](../packages/simcase/em_moving_conductor3d.md#한계) |
| `W-RICHARDS-SOLUTE-DISPERSION` | 용질 기법의 수치 분산이 흐름을 따라, 또는 농도가 흐름을 가로질러 변하는 곳에서 흐름을 가로질러 물리 분산의 0.22를 넘음: 전선이 10 % 이상 넓게 퍼짐; 또는 염이 쌓인 증발 표면 아래에서 상류 기법의 흐름 방향 비가 0.1을 넘음(그곳의 염이 최대 약 50 r % 낮음). | 메시지에 적힌 방향의 요소를 줄이세요 | [richards2d › 용질](../packages/simcase/richards2d.md#용질) |

### 시간 간격이나 표본이 너무 성김

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-TIME-STEP` | 과도 해석의 시간 단계가 너무 김: 해석 형식마다 어림한 시간 오차가 그 한계를 넘음. 메시지가 더 짧은 단계를 알리거나 적응 걸음을 권함. | 메시지가 준 간격을 쓰고, 그 절반과 비교하세요 | [thermal_transient2d › 긴 단계의 시간 오차](../packages/simcase/thermal_transient2d.md#긴-단계의-시간-오차) |
| `W-TRANSIENT-OVERSHOOT` | 과도 온도나 간극 수압이 원천 없이 가질 수 있는 값을 벗어남: 요소에 비해 시간 단계가 너무 짧음. | 요소에 비해 간격이 너무 짧습니다. 요소를 줄이거나 첫 간격을 늘리세요 | [thermal_transient2d › 경계 표본과 초기 일치](../packages/simcase/thermal_transient2d.md#경계-표본과-초기-일치) |
| `W-STEP-UNBOUNDED` | 과도 study의 시간 간격이 저장 시각 그대로이거나, 최대 시간 간격이 따라갈 변화에 비해 긺. | `study.time.maximum_step`을 메시지가 준 값 이하로 정하세요 | [moisture3d › 키](../packages/simcase/moisture3d.md#키) |
| `W-FEW-TIME-STEPS` | 구조 진동에 비해 시간 단계가 김: 한 주기에 10개보다 적으면 주기가 길게 나오고 저장 시각이 최댓값을 놓칠 수 있으며, 여러 주기를 지나면 이력이 늦어짐. | 운동의 한 주기에 10걸음 이상 쓰세요 | [mechanics_transient3d › 한계](../packages/simcase/mechanics_transient3d.md#한계) |
| `W-PHASE-STEP` | 한 시간 걸음 안에서 많은 절점이 완전히 녹거나 얼었음. | 간격을 줄여 한 걸음에 경계면이 지나는 절점을 줄이세요 | [thermal_phase_change2d › 결과](../packages/simcase/thermal_phase_change2d.md#결과) |
| `W-LOAD-STEPS` | 소성 하중 경로의 하중 계수가 너무 적음. 변위나 반력이 5 % 넘게 틀림. | 하중 계수를 늘리고 비교하세요 | [mechanics_plasticity3d › 한계](../packages/simcase/mechanics_plasticity3d.md#한계) |
| `W-INPUT-JUMP` | 시간에 따라 바뀌는 입력이 실행 중에 불연속으로 뜀: 그 뒤로 BDF2가 시간 1차가 됨. 메시지가 그 시각을 알림. | 뛰는 순간에 시각을 두고 그 뒤를 잘게 나누거나, 입력을 서서히 바꾸세요 | [transient_buoyant_flow › 진단과 오류](../packages/simcase/transient_buoyant_flow.md#진단과-오류) |
| `W-CURRENT-STEP` | 전류가 한 시간 단계 안에 켜지거나 뜀: 그 단계의 전압과 장이 시간 간격에 달림. | `backward_euler_steps`를 2로 하거나 전류를 서서히 올리세요 | [em_transient_eddy3d › 포화 철심](../packages/simcase/em_transient_eddy3d.md#포화-철심) |
| `W-CHARGE-REVERSAL` | 시간 걸음이 물질의 이완 시간에 비해 길어, 그곳에서 이완하는 전하의 부호가 풀이에서 뒤집힘. | 메시지가 말하는 영역의 이완 시간 ε/σ의 2.4배보다 간격을 짧게 하거나 `backward_euler`를 쓰세요 | [em_electroquasistatic2d › 경고](../packages/simcase/em_electroquasistatic2d.md#경고) |
| `W-WAVEFORM-SAMPLING` | 시간 간격이 구동 파형을 따라가지 못함. | 한 주기에 메시지가 요구하는 만큼 걸음을 넣고, 표의 꺾이는 점에 시각을 두세요 | [em_electroquasistatic2d › 경고](../packages/simcase/em_electroquasistatic2d.md#경고) |
| `W-PERIODIC-STATE` | 한 주기로 쓴 구간이 정착한 주기 상태가 아닐 수 있음. | 주기를 더 돌리고 마지막 두 주기를 비교하세요 | [em_transient_eddy2d › 철손](../packages/simcase/em_transient_eddy2d.md#철손) |
| `W-ROTOR-STEP` | 회전자가 미끄럼 원에서 고르지 않은 걸음으로 돎: 유도 전압과 전류가 틀릴 수 있음. | 회전자 각도를 같은 간격으로 나누세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-CIRCUIT-IMPULSE` | 콘덴서의 전압이나 코일의 자속이 한 시간 단계 안에서 뛰어, 그때의 전류나 전압이 회로가 아니라 단계를 따름. | 전원을 서서히 올리거나, 실제 회로에 있는 저항을 넣거나, 시정수보다 짧은 간격을 쓰세요 | [em_transient_eddy2d › 회로](../packages/simcase/em_transient_eddy2d.md#회로) |
| `W-DIODE-CHATTER` | 다이오드가 시간 단계마다 상태를 바꿈. 상태가 회로가 아니라 단계를 따름. | 그곳의 다이오드 상태를 읽지 마세요. 간격을 줄이고 둘레의 회로를 확인하세요 | [em_transient_eddy2d › 회로](../packages/simcase/em_transient_eddy2d.md#회로) |
| `W-STEP-HALVES-DISAGREE` | 시간에 따른 실행의 한 시간 단계와 같은 구간을 반 단계 둘로 푼 결과가 한 전극에 부호가 반대이거나 두 배 넘게 다른 전류를 준다(전류가 정해진 전극이면 평균 고체 전위가 ln 2/(α f)보다 더 다르다). 그 단계는 전류를 분해하지 못한다. 너무 성기거나 해가 여럿일 수 있다. 연구 전체에서 시간 단계를 줄이거나, 전류가 바뀌는 곳의 단계를 세분한다. | 전체 간격을 줄이거나, 전류가 변하는 곳의 간격을 줄이세요 | [electrochemistry2d › 결과](../packages/simcase/electrochemistry2d.md#결과) |
| `W-TRACE-LIMITED` | 입자나 광선 추적이 한도에 걸려 경로를 끝냈거나 모델이 맞는 범위를 벗어났거나 경로에 비해 단계가 거침. 무엇인지 메시지가 밝힘. | 메시지를 따르세요. 한도를 올리거나 `steps_per_interval`을 늘리고, 더 잘게 나눈 실행과 비교하세요 | [tracing3d › 결과](../packages/simcase/tracing3d.md#결과) |
| `W-BAND-RESOLUTION` | 대역 값이 틀릴 수 있음: 푼 주파수 사이에 공진이 있거나, 있는지 알 수 없음. | 메시지에 적힌 대역당 진동수 개수로 풀고 경고를 다시 읽으세요 | [acoustic_bands › 경고와 경고가 놓치는 것](../packages/simcase/acoustic_bands.md#경고와-경고가-놓치는-것) |
| `W-LOAD-STEP` | 상장 하중 단계가 하중을 10 % 넘게 올리며 균열을 길이 척도의 두 배 넘게 키움. 그러면 균열 경로와 길이가 하중 단계에 따라 달라짐. | 메시지에 적힌 단계 둘레에 하중 계수를 더하고 균열을 비교하세요 | [mechanics_phase_field_fracture3d › 실행](../packages/simcase/mechanics_phase_field_fracture3d.md#실행) |
| `W-STEP-ERROR-ESTIMATE` | 시간에 따른 전기화학 실행의 판정한 시간 단계와 같은 구간을 반 단계 둘로 푼 결과에서, 전극 전류 오차의 단계 배가 추정값 2 \|I - I_half\| / \|I_half\|(후진 Euler)이 2 %를 넘는다. 그 단계는 검증의 5 %까지 전류를 분해하지 못하며, 뒤 단계들은 오차가 줄어들 때까지 그 오차를 이어받는다. 급변 직후의 첫 단계는 늘 그 정도로 틀리므로 시간을 등급화한다. 단계는 많아야 1.2배씩 키우고, 첫 단계는 전극의 셀이 허락하는 것보다 짧지 않게 한다(셀은 sqrt(D dt)보다 작아야 한다). | 메시지에 적힌 시각의 시간 간격을 줄이세요 | [electrochemistry2d › 결과](../packages/simcase/electrochemistry2d.md#결과) |
| `W-RESONANCE-SKIPPED` | 훑은 진동수 사이의 공진이 적힌 어떤 진동수보다 물체를 크게 움직임: 훑기가 봉우리를 건너뜀. | 메시지에 적힌 공진 둘레에 적힌 간격으로 진동수를 더하세요 | [mechanics_harmonic3d › 공진 찾기](../packages/simcase/mechanics_harmonic3d.md#공진-찾기) |
| `W-METAL-START` | 준정전 실행의 첫 시각에는 금속의 전하가 아직 움직이지 않아, 그때의 손실과 전도 전류는 뜻이 없음. | 인덱스 0의 값을 빼거나 전압을 0 V에서 시작하세요 | [em_electroquasistatic2d › 입력](../packages/simcase/em_electroquasistatic2d.md#입력) |
| `W-CHARGE-TIME-STEP` | 시간 걸음을 모두 반으로 나누면 전하나 전류가 크게 달라짐. 가장 큰 값의 약 3 %보다 많이 틀림. | 메시지에 적힌 배수만큼 시간 간격을 줄이세요 | [em_electroquasistatic2d › 경고](../packages/simcase/em_electroquasistatic2d.md#경고) |
| `W-LOAD-RESOLUTION` | 과도 해석의 한 단계가 가장 작은 단계에서도 시간에 따라 주어진 하중을 풀어내지 못했거나, 고정 단계가 풀어내지 못함. 결과가 그 하중의 일부를 놓쳤을 수 있음. | 하중이 바뀌는 시각을 중단점으로 주거나 더 작은 단계를 쓰십시오 | [transient_conjugate_heat › 경고](../packages/simcase/transient_conjugate_heat.md#경고) |

### 역학: 이론이나 하중의 범위

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-SMALL-STRAIN` | 작은 변형률 이론의 해가 그 이론이 성립하지 않을 만큼 크게 돌거나 변형되거나 좌굴에 가까움. | 대변형 종류를 쓰세요. 예: `mechanics.hyperelasticity3d`, `mechanics.frame_large_displacement3d` | [frame3d › 실행이 자기 답에 대해 알리는 것](../packages/simcase/frame3d.md#실행이-자기-답에-대해-알리는-것) |
| `W-THERMAL-BUCKLING` | 얇은 부품이 그 온도에 이르기 전에 좌굴하는데 선형 풀이는 이를 보이지 못함: 실제 처짐은 훨씬 큼. | 부품의 한 끝을 미끄러지게 하거나, 더 두껍게 또는 짧게 하거나, 온도 변화를 메시지의 값보다 작게 하세요 | [mechanics_thermoelastic3d › 얇은 부품의 좌굴](../packages/simcase/mechanics_thermoelastic3d.md#얇은-부품의-좌굴) |
| `W-CHANNEL-DEFORMED` | 부품이 변형해 유체가 지나는 통로의 폭이 3 % 넘게 바뀌는데, 유동은 변형하지 않은 통로에서 풀었음. | 변형한 형상에서 유동을 다시 풀거나 부품을 더 단단하게 하세요 | [multiphysics_document › 유체가 부품을 미는 힘](../packages/simcase/multiphysics_document.md#유체가-부품을-미는-힘) |
| `W-PEAK-BETWEEN-TIMES` | 과도 연구의 가장 큰 열응력이 결과에 구조를 풀어 담지 않은 시각이나 연구 시각 사이에 있거나 있을 수 있음: 담은 시각의 최댓값이 1 % 넘게 작거나 작을 수 있음. 어느 쪽인지는 메시지에 있음. | 메시지의 시각을 `study.structure_time`이나 `study.time`에 더하거나, `study.structure_time`을 지우세요 | [multiphysics_document › 켜고 끄는 전류](../packages/simcase/multiphysics_document.md#켜고-끄는-전류) |
| `W-DEFLECTION-LARGE` | 변위가 두께보다 커서 솔버가 가정한 작은 변위를 벗어남. | 처짐이 두께만큼 커진 뒤의 하중 계수는 쓰지 마세요 | [mechanics_laminate › 결과](../packages/simcase/mechanics_laminate.md#결과) |
| `W-YIELD-EXCEEDED` | 탄성 골조의 섬유 응력이 재료의 항복 응력을 넘음. 그 상태 너머의 경로는 그 재료에서 물리적이지 않음. | 메시지가 말하는 상태보다 앞의 상태만 쓰세요 | [frame_large_displacement3d › 하는 것과 하지 않는 것](../packages/simcase/frame_large_displacement3d.md#하는-것과-하지-않는-것) |
| `W-FORCE-BALANCE` | 지지의 힘과 하중이 반올림 오차보다 크게 어긋남: 이 실행의 힘을 쓰지 말 것. | 이 실행의 힘을 쓰지 마세요. 판이나 쉘이 폭에 비해 지나치게 얇은지 확인하세요 | [mechanics_shell › 결과](../packages/simcase/mechanics_shell.md#결과) |
| `W-MODES-INCOMPLETE` | 모드 중첩에 쓴 모드가 질량이나 가진 대역의 위쪽 끝을 적잖이 빠뜨림. | 빠진 질량이나 대역이 문제되지 않을 때까지 모드를 더 구하세요 | [mechanics_response_spectrum3d › 키](../packages/simcase/mechanics_response_spectrum3d.md#키) |
| `W-FREQUENCY-ROUNDING` | 가늘고 긴 물체의 고유 진동수가 반올림으로 1 % 넘게 달라질 수 있음. | 이 물체의 가장 낮은 진동수에 기대지 마세요. 보 공식과 비교하세요 | [state_space3d › 진동하는 부품](../packages/simcase/state_space3d.md#진동하는-부품) |
| `W-CLOSE-MODES` | 고유 진동수가 서로 가까운데 SRSS가 그 최댓값을 서로 무관하다고 보고 더함. CQC로는 가장 큰 값이 적잖이 달라짐. | 조합을 `"cqc"`로 하세요 | [mechanics_response_spectrum3d › 키](../packages/simcase/mechanics_response_spectrum3d.md#키) |
| `W-RIGID-MODES` | 설계 스펙트럼의 정점보다 높은 모드는 일부가 바닥과 함께 움직이는데 조합은 그 부분을 서로 무관하다고 봄. 부호대로 더하면 가장 큰 값이 적잖이 달라짐. | 메시지가 말하는 개수만큼만 모드를 구하세요 | [mechanics_response_spectrum3d › 키](../packages/simcase/mechanics_response_spectrum3d.md#키) |
| `W-MODEL-ERROR` | 축소 모델의 오차 추정이 어떤 입력과 출력의 쌍에서 1 %를 넘음. | `frequency_limit`을 올려 모드를 더 남기세요. 수가 그대로면 가장 낮은 진동수를 실측이나 손계산과 비교하세요 | [state_space3d › 진동하는 부품](../packages/simcase/state_space3d.md#진동하는-부품) |
| `W-LARGE-STATIC-DEFORMATION` | 도는 물체의 정적 변형이 고른 풀이 방식이 가정한 범위보다 큼. | `"static_deformation": "large"`로 하세요. 변형률 0.05를 넘으면 선형 재료 법칙도 끝납니다 | [mechanics_rotating_modes3d › 작은 정적 변형과 큰 정적 변형](../packages/simcase/mechanics_rotating_modes3d.md#작은-정적-변형과-큰-정적-변형) |
| `W-PRESTRESS-UNSTABLE` | 초기 응력의 정적 하중이 정적 해의 지지만으로는 이미 물체를 좌굴시킴. 정적 상태는 물체가 유지할 수 있는 상태가 아님. | 정적 하중을 줄이거나 실제와 같이 지지하세요. `mechanics.buckling3d`로 이 일이 시작되는 하중을 구할 수 있습니다 | [mechanics_rotating_modes3d › 정적 풀이의 지지가 따로 있을 때](../packages/simcase/mechanics_rotating_modes3d.md#정적-풀이의-지지가-따로-있을-때) |
| `W-PRESTRESS-SUPPORT-RELEASED` | 초기 응력의 정적 해가 잡은 성분을 좌굴이나 진동에서는 잡지 않음. 그 반력이 일정한 하중으로 남는다고 봄. | 그 반력으로 계속 미는 것이 정말 있을 때만 받아들이세요. 아니면 두 지지를 같게 하세요 | [mechanics_rotating_modes3d › 정적 풀이의 지지가 따로 있을 때](../packages/simcase/mechanics_rotating_modes3d.md#정적-풀이의-지지가-따로-있을-때) |
| `W-FATIGUE-UNBOUNDED` | 피로 손상이 무한대인 곳이 있음. 센 사이클의 평균 응력이 인장 강도에 이르거나 합이 표현할 수 있는 가장 큰 수를 넘음. | 응력을 낮추거나 단위와 S-N 곡선을 확인하세요. 곡선이 다루는 범위를 넘은 응력입니다 | [fatigue_life › 결과](../packages/simcase/fatigue_life.md#결과) |
| `W-FATIGUE-SIGN` | 피로를 세는 등가 응력이 응력의 부호 바뀜을 놓침. 수명이 실제보다 훨씬 길게 나올 수 있음. | 다른 `equivalent_stress_measure`로도 계산하고 짧은 쪽 수명을 쓰세요 | [fatigue_life › 결과](../packages/simcase/fatigue_life.md#결과) |
| `W-ITERATION-LIMIT` | 최적화가 수렴하기 전에 반복 한도에서 멈춤. 결과는 최적해가 아님. | 수렴할 때까지 `iteration_limit`를 늘리세요 | [mechanics_topology3d › 키](../packages/simcase/mechanics_topology3d.md#키) |
| `W-JOINT-SLIPS` | 볼트 이음의 면을 따라 밀거나 비트는 힘이 마찰로 버틸 만한 크기를 넘음. 실제 부품은 미끄러지는데 이 풀이는 붙여 둠. | 볼트 힘을 키우거나 볼트를 늘리세요. 메시지의 마찰 계수를 실제 값과 비교하세요 | [mechanics_connections3d › 이음이 미끄러질까](../packages/simcase/mechanics_connections3d.md#이음이-미끄러질까) |
| `W-JOINT-OPENS` | 붙여서 푼 두 부품의 이음에 인장인 곳이 있음. 실제로는 그곳이 벌어지는데 이 풀이에는 접촉이 없음. | 이음이 눌린 채로 있도록 볼트 힘을 키우거나, 접촉 문서로 이음을 푸세요 | [mechanics_connections3d › 볼트 이음](../packages/simcase/mechanics_connections3d.md#볼트-이음) |
| `W-BOLT-PUSHES` | 하중을 받은 볼트가 밂. 실제 볼트는 밀지 못하고 헐거워짐. | 이 볼트의 결과를 쓰지 마세요. `axial_force`를 키우거나 이음을 바꾸세요 | [mechanics_connections3d › 경고의 뜻](../packages/simcase/mechanics_connections3d.md#경고의-뜻) |
| `W-LOAD-ON-SUPPORT` | 지지가 잡은 성분에 하중이 있음. 그만큼은 지지로 바로 가서 아무것도 누르지 않음. | 하중을 자유로운 경계나 성분으로 옮기거나 지지를 없애세요 | [mechanics_shell_modes › 키](../packages/simcase/mechanics_shell_modes.md#키) |
| `W-CRACK-LENGTHS` | 커지는 균열의 수명을 구하기에 푼 길이가 적음. 하나 걸러 빼면 수명이 많이 바뀌거나 끝나는 모양이 달라짐. | `crack_length_count`를 늘리고 수명을 비교하세요 | [crack_life › 결과](../packages/simcase/crack_life.md#결과) |
| `W-CRACK-GROWTH-SCALE` | 균열 진전 수명의 응력 확대 계수와 재료 상수가 같은 단위라기에는 너무 동떨어졌거나, 한 주기에 균열이 길이의 10분의 1 넘게 자람. | 균열 진전 재료 상수의 단위를 확인하세요. 특히 MPa √m와 Pa √m를 살피세요 | [crack_life › 키](../packages/simcase/crack_life.md#키) |
| `W-CRACK-END` | 균열 앞면이 하중을 받거나 고르지 않게 잡힌 면에서 끝남. 그 끝에는 K가 없음. | 그 끝에서는 K를 찾지 말고, 앞면의 나머지에서 K를 읽으세요 | [mechanics_crack3d › 결과](../packages/simcase/mechanics_crack3d.md#결과) |
| `W-MEAN-DILATATION-SOFT` | 평균 팽창을 쓴 10절점 사면체가 굽힘에 비해 너무 거침. 결과가 크게 지나치게 무를 수 있음. | 두께 방향으로 요소를 3개 이상 넣고 비교하세요 | [mechanics_finite_plasticity3d › 너무 무른 요소의 경고](../packages/simcase/mechanics_finite_plasticity3d.md#너무-무른-요소의-경고) |
| `W-CRACK-FACES-OVERLAP` | 균열의 두 면이 끝이나 앞면(K_I이 음수), 또는 그 뒤에서 서로 겹침. 두 면의 접촉을 풀지 않음. | 이 K_I을 쓰지 마세요. 닫힌 균열에는 접촉이 필요한데 이 종류는 다루지 않습니다 | [mechanics2d › 균열에 비해 성긴 격자](../packages/simcase/mechanics2d.md#균열에-비해-성긴-격자) |
| `W-LOAD-ABOVE-LIMIT` | 하중 경로가 전체 하중 아래(하중 계수 < 1)에서 극한점에 이름. 골조나 쉘이 주어진 하중을 견디지 못함. | 골조가 주어진 하중 전에 무너집니다. 하중을 줄이거나 골조를 튼튼하게 하세요 | [frame_large_displacement3d › 결과](../packages/simcase/frame_large_displacement3d.md#결과) |
| `W-BIFURCATION-BELOW-LOAD` | 하중 경로가 전체 하중 아래(0 < 하중 계수 < 1)에서 분기점을 지남. 완전한 구조는 좌굴하지 않은 가지에서만 하중을 견디며 그 가지는 분기점 너머에서 불안정함. 불완전한 구조는 그곳에서 좌굴함. | 하중의 1e-3쯤 되는 옆 하중 같은 작은 결함을 넣고 그 경로를 따라가세요 | [frame_large_displacement3d › 하는 것과 하지 않는 것](../packages/simcase/frame_large_displacement3d.md#하는-것과-하지-않는-것) |
| `W-PATH-JUMP` | 하중 제어 단계가 극한점을 지나 경로의 다른 가지로 건너뛰었을 수 있음. 호장법으로 경로를 따라갈 것. | `"control": "arc_length"`로 다시 돌리세요 | [frame_large_displacement3d › 결과](../packages/simcase/frame_large_displacement3d.md#결과) |
| `W-CRITICAL-POINT-PASSED` | 하중 경로가 다른 경고가 말하지 않는 극한점이나 분기점을 지남. 하중 제어에서 두 하중 계수 사이에 있어 위치도 종류도 정해지지 않거나, 쉘 경로에서 전체 하중을 넘은 곳에 있음. | `"control": "arc_length"`로 경로를 따라가면 그 점의 위치가 나옵니다 | [frame_large_displacement3d › 결과](../packages/simcase/frame_large_displacement3d.md#결과) |
| `W-CRITICAL-POINT-UNPLACED` | 호장법 경로의 임계점을 엔진의 허용 오차까지 정하지 못함. 그 구간을 보고하며, 호장법 단계가 다른 가지로 건너갔을 수 있음. | 요약에 있는 구간을 쓰고, 더 짧은 호 길이로 다시 돌리세요 | [frame_large_displacement3d › 결과](../packages/simcase/frame_large_displacement3d.md#결과) |
| `W-PATH-BRANCH-UNSURE` | 가장 짧은 단계까지 줄여도 하중 경로의 단계가 가지 연속성 검사를 통과하지 못함: 현의 가운데 가까이에 상태가 없으므로 단계가 가지를 바꾸었을 수 있음. | `path.arc_length.minimum`과 `maximum`을 줄여 다시 돌리고, 첫 극한점 아래에서는 하중 제어와 비교하세요 | [frame_large_displacement3d › 결과](../packages/simcase/frame_large_displacement3d.md#결과) |
| `W-PATH-END-UNSTABLE` | 마지막 상태가 불안정함: 이 하중을 받는 실제 구조는 그 상태에 머물지 않음. 경로가 가지를 바꾸었을 수도 있음. 음의 고유값 수가 정해지지 않았으면, 경고는 마지막 상태의 안정성이 정해지지 않았다고 말함. | 마지막 상태를 버티는 상태로 보지 마세요. 첫 극한점 아래의 경로를 읽으세요 | [frame_large_displacement3d › 하는 것과 하지 않는 것](../packages/simcase/frame_large_displacement3d.md#하는-것과-하지-않는-것) |
| `W-FRAME-ENGINE` | 대변위 골조 엔진의 그 밖의 경고. 내용은 메시지에 그대로 있음. | 메시지의 글을 읽으세요. 엔진이 한 말 그대로입니다 | [frame_large_displacement3d › 결과](../packages/simcase/frame_large_displacement3d.md#결과) |
| `W-PATH-DOUBLED-BACK` | 호장법 상태가 경로가 떠났던 같은 경로의 앞 상태 가까이로 돌아옴: 경로가 이미 따라간 가지로 되돌아갔거나, 평형 경로가 닫힌 고리일 수 있음. | 절반 간격으로 다시 푼 결과를 메시지에서 읽으세요. 거기서도 되돌아왔으면 호 길이를 제한하고, 되돌아온 뒤의 상태를 쓰기 전에 두 경로를 비교하세요 | [frame_large_displacement3d › 결과](../packages/simcase/frame_large_displacement3d.md#결과) |
| `W-LIMIT-POINT-CONTRADICTED` | 호장법 경로의 상태가 자리 잡은 극한점과 어긋남: 어떤 상태가 앞뒤 극한점의 하중 계수 범위를 벗어나거나, 임계점 지표가 바뀌지 않았는데 하중 계수가 방향을 바꿈. 경로가 이미 따라간 가지로 거꾸로 들어갔거나 극한점을 놓쳤을 수 있음. | 적힌 극한점을 아직 쓰지 마세요. 가장 큰 호 길이를 줄여 다시 풀고 극한점을 비교하세요 | [frame_large_displacement3d › 결과](../packages/simcase/frame_large_displacement3d.md#결과) |
| `W-FORCE-PAST-PEAK` | 쉘 하중 경로에서 값을 준 변을 움직이는 힘이 커졌다가 줄어듦. 상태는 값을 붙들고 있는 동안만 안정하며, 힘으로 미는 쉘은 가장 큰 힘에서 뛰어넘음. | 실제 쉘을 힘으로 민다면 최고점을 견디는 하중으로 보세요. 그 뒤의 상태는 변위를 붙잡고 있을 때만 맞습니다 | [shell_large_displacement3d › 결과](../packages/simcase/shell_large_displacement3d.md#결과) |
| `W-UNSTABLE-BEFORE-LOAD` | 쉘이 하중을 받기 전에 온도만으로 좌굴하거나 뛰어넘음. 하중 경로가 실제 쉘과 다를 수 있는 상태에서 시작함. | 온도와 지지를 확인하세요. 맞다면 열만으로 좌굴하는 쉘이니 그것부터 푸세요 | [shell_large_displacement3d › 결과](../packages/simcase/shell_large_displacement3d.md#결과) |
| `W-PLASTIC-BIFURCATION` | 소성 경로가 물체가 다른 모양을 가질 수 있는 하중을 지남. 완전하지 않은 실제 물체는 이 하중 가까이에서 휘거나 주름지거나 잘록해질 수 있음. | 하중 단계를 두 배로 늘려 푸세요. 답이 그대로면 물체가 휠 쪽으로 작은 하중을 더해 다시 푸세요 | [mechanics_finite_plasticity3d › 갈림의 경고](../packages/simcase/mechanics_finite_plasticity3d.md#갈림의-경고) |
| `W-UNSTABLE-EQUILIBRIUM` | 계산한 큰 변형은 균형이지만 안정하지 않음. 실제 물체는 이 모양에 머물지 않고 휘거나 접히거나 다른 모양으로 넘어감. | 물체가 휠 쪽으로 작은 하중을 더하거나 더 작은 하중을 푸세요 | [mechanics_hyperelasticity3d › 실행](../packages/simcase/mechanics_hyperelasticity3d.md#실행) |
| `W-CORIOLIS-LEFT-OUT` | 한 조각으로 구한 도는 바퀴의 진동수에는 코리올리 힘이 없는데, 그 힘이 진동수를 1 % 넘게 바꾸거나 그 영향을 정할 수 없음. | 메시지에 적힌 변화를 진동수의 불확실성으로 보세요. 그것이 너무 크면 바퀴 전체를 회전체로 푸세요 | [mechanics_cyclic3d › 회전수와 코리올리 힘](../packages/simcase/mechanics_cyclic3d.md#회전수와-코리올리-힘) |
| `W-NEAR-BUCKLING` | 정적 하중이 진동 모드의 탄성 강성을 열에 아홉 넘게 없앰: 하중이 조금만 늘어도 진동수가 크게 바뀌거나 물체가 좌굴함. | 물체의 임계 하중을 구하세요. 하중이 조금만 달라도 크게 바뀌는 진동수이니 그대로 믿지 마세요 | [mechanics_cyclic3d › 회전수와 코리올리 힘](../packages/simcase/mechanics_cyclic3d.md#회전수와-코리올리-힘) |
| `W-SPEED-REFUSED` | 주어진 속도 가운데 일부에는 결과가 없음: 그 속도에서 정적 하중이 바퀴를 좌굴시키거나 임계 속도를 넘음. | 비어 있는 속도마다 적힌 까닭을 읽으세요. 다른 속도의 결과는 그대로 씁니다. 임계 속도를 넘는 속도는 빼세요 | [mechanics_cyclic3d › 회전수와 코리올리 힘](../packages/simcase/mechanics_cyclic3d.md#회전수와-코리올리-힘) |
| `W-OPEN-CUT` | 조각의 절단면이 아닌 면이 이웃 조각에 닿아 있는데 이어지지 않고 틈처럼 벌어져 있음. | 이름이 나온 면에서 조각을 잘랐다면 그 면을 절단면에 더하세요. 실제로 틈이 있으면 경고를 받아들이세요 | [cyclic_symmetry3d › 형상](../packages/galerkin/cyclic_symmetry3d.md#형상) |
| `W-PLATE-THICK` | 잡은 변 사이의 길이에 비해 판이 너무 두꺼워 판 이론이 맞지 않음. | 두께와 직사각형의 단위를 확인하세요. 맞다면 그 부품을 3D 고체로 푸세요 | [mechanics_shell › 선반: 받침이 답을 정합니다](../packages/simcase/mechanics_shell.md#선반-받침이-답을-정합니다) |
| `W-SHELL-THICK` | 두꺼운 굽은 셸에 걸린 압력: 하중이 가운데 면에 걸리고, 응력이 실제보다 낮게 나옴. | 압력을 실제로 닿는 면에 맞게 환산하세요. 응력이 필요하면 그 부품을 3D 고체로 푸세요 | [mechanics_shell › 두껍고 굽은 셸의 압력](../packages/simcase/mechanics_shell.md#두껍고-굽은-셸의-압력) |
| `W-EDGE-STRESS` | 판이나 셸의 가장 작은 여유 배수나 가장 큰 응력을 변이나 모서리 옆에서 읽었으며, 그 변이나 모서리에서는 더 나쁨. | 메시지가 말한 값을 쓰거나 메시를 더 나누세요. 끝이 없는 모서리의 값으로 강도를 판단하지 마세요 | [mechanics_shell › 변과 모서리의 응력](../packages/simcase/mechanics_shell.md#변과-모서리의-응력) |
| `W-POINT-STRESS` | 판이나 셸의 가장 큰 응력이 점하중 자리에 있음: 메시를 줄일수록 커짐. | 이 응력을 쓰지 마세요. 힘을 실제로 닿는 넓이에 나누거나 그 점에서 떨어진 곳의 응력을 읽으세요 | [mechanics_shell › 점하중 아래의 응력](../packages/simcase/mechanics_shell.md#점하중-아래의-응력) |
| `W-CRACK-CLOSING` | 상장 균열이 눌려 닫히거나 전단되는데 분할(none 또는 volumetric-deviatoric)이 그 접촉(부서진 띠를 가로지르는 법선 압축)의 일부를 버림. 눌려 닫힌 곳의 반력은 너무 낮음. 미끄러지는 띠도 이를 일으킬 수 있으며 그때 반력은 맞을 수 있음. 스펙트럼 분할을 쓸 것. 단, 그 실행이 W-BAND-LOCKING을 내면 예외. | 균열이 눌려 닫히는 곳에는 분할 `"spectral"`을 쓰고 `W-BAND-LOCKING`이 나오는지 보세요 | [mechanics_phase_field_fracture3d › 실행](../packages/simcase/mechanics_phase_field_fracture3d.md#실행) |
| `W-BAND-LOCKING` | 상장 균열의 부서진 띠가 마찰 없는 균열이 견딜 수 없는 견인력(닫힌 띠의 전단, 열린 띠를 가로지르는 모든 견인력)을 분할이 남겨 지님(미끄러지는 spectral, 열린 띠의 volumetric-deviatoric). 그곳의 반력은 너무 큼. 이 엔진의 어떤 분할도 미끄러지는 균열을 풀어 주지 않음. | 반력을 실제보다 크다고 보세요. 이 접촉을 맞게 푸는 분할은 없습니다. 날카로운 균열을 푸는 종류와 비교하세요 | [mechanics_phase_field_fracture2d › 실행](../packages/simcase/mechanics_phase_field_fracture2d.md#실행) |
| `W-STRENGTH` | 손상되지 않은 재료의 응력이 상장 길이 척도의 균일 강도의 0.8을 넘음. 균열 인성이 아니라 강도가 지배할 수 있음. | 재료의 측정 강도가 나오도록 `length_scale`을 정하고 최대 하중을 비교하세요 | [mechanics_phase_field_fracture3d › 실행](../packages/simcase/mechanics_phase_field_fracture3d.md#실행) |
| `W-POISSON` | 선형 사면체에서 푸아송 비가 1/2에 가까움. 체적 잠김으로 변위와 에너지 해방률이 작게 나옴. | 푸아송비를 0.49 이하로 하거나 균열 하중을 불확실한 값으로 보세요 | [mechanics_phase_field_fracture3d › 실행](../packages/simcase/mechanics_phase_field_fracture3d.md#실행) |
| `W-ROUNDING-UNCERTAIN` | 반올림이 동적 응답을 자기 크기의 1e-6보다 많이 움직였을 수 있음. 감쇠가 작은 공진 가까이의 주파수이거나 아주 가늘고 긴 물체임. | 진동수를 공진에서 조금 옮기거나 감쇠를 주세요 | [mechanics_harmonic3d › 지지와 실행](../packages/simcase/mechanics_harmonic3d.md#지지와-실행) |
| `W-DESIGN-UNIFORM` | 위상 최적화가 거의 고른 설계인 채로 멈춤. 배치가 나오기 전에 멈췄을 수 있음. | `relative_tolerance`를 1e-3처럼 줄여 다시 푸세요 | [mechanics_topology2d › 실행이 설계에 대해 알리는 것](../packages/simcase/mechanics_topology2d.md#실행이-설계에-대해-알리는-것) |

### 접촉과 양해법 동역학

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-CONTACT-MISSED` | 접촉 짝의 두 면이 종속 절점 사이에서 겹치는데 접촉력이 없거나 모자람. 또는 두 면이 마주 보지 않음. | 두 접촉 경계의 요소를 줄이고, 두 면이 마주 보는지 확인하세요 | [mechanics_contact3d › 실행](../packages/simcase/mechanics_contact3d.md#실행) |
| `W-CONTACT-COARSE` | 접촉 자리에 요소가 모자라 힘도 틀릴 수 있음, 또는 오목한 면의 평평한 조각이 만들었을 수 있는 힘. | 두 접촉 경계의 요소를 줄여 접촉 자리에 절점이 3개 이상 들어가게 하세요 | [mechanics_contact3d › 실행](../packages/simcase/mechanics_contact3d.md#실행) |
| `W-CONTACT-PRESSURE` | 메시가 접촉력에는 충분하지만 최대 접촉 압력에는 모자람. | 힘은 써도 됩니다. 최대 압력을 얻으려면 두 경계의 요소를 줄이세요 | [mechanics_contact3d › 접촉 영역의 요소 수](../packages/simcase/mechanics_contact3d.md#접촉-영역의-요소-수) |
| `W-CONTACT-FACETS` | 접촉 짝의 휜 면이 2차 곧은 요소에서 삼각형의 방향을 씀: 가장 큰 접촉 압력이 크게 다를 수 있음(잰 곳에서 5~34 %); 휜 요소가 그것을 줌. | 가장 큰 압력이 필요하면 스터디에 `"element_shape": "curved"`를 쓰세요. 힘은 몇 % 안입니다 | [cad_document_v17 › 11.9 거절과 경고](../packages/simcase/cad_document_v17.md#119-거절과-경고) |
| `W-SEPARATED-COARSE` | 메시가 넓이의 10 %를 넘게 가르지 못한 separated 짝(그 삼각형의 절점이 모두 붙은 바디를 통해 두 바디에 붙음): 거기서 두 바디는 떨어져 있지 않음; 메시 크기를 줄일 것. | 몫이 10 % 아래가 될 때까지 짝의 면에 더 작은 메시 크기를 주세요 | [cad_document_v17 › 16. 메시가 가르지 못하는 separated 짝](../packages/simcase/cad_document_v17.md#16-메시가-가르지-못하는-separated-짝) |
| `W-CONTACT-RESOLUTION` | 최대 힘에서 형성된 절점이 20개보다 적은 곡면 접촉부(엔진의 검사): 연속체보다 훨씬 뻣뻣함; 닿는 곳의 면을 세분할 것. | 닿는 곳의 면을 잘게 나눠 힘을 받는 절점이 20개 이상 되게 하세요 | [mechanics_explicit3d › 실행 뒤](../packages/simcase/mechanics_explicit3d.md#실행-뒤) |
| `W-CONTACT-SPHERE-SIZE` | 반지름이 접촉면 변의 중앙값의 두 배보다 작은 강체 구: 면 절점 사이에 앉을 수 있고, 그렇게 성긴 면에서 그 힘은 너무 큼. | 그 경계에 메시지가 준 요소 크기를 쓰세요 | [mechanics_explicit3d › 실행 뒤](../packages/simcase/mechanics_explicit3d.md#실행-뒤) |
| `W-CONTACT-FACING` | 시작에서 어느 면도 강체 면 쪽으로 60도 안에 돌아 있지 않은 접촉 경계: 그 모서리만 닿을 수 있고, 물체의 나머지는 보이지 않게 면을 지나감. | 표면과 만나는 면의 이름을 쓰세요 | [mechanics_explicit3d › 실행 뒤](../packages/simcase/mechanics_explicit3d.md#실행-뒤) |
| `W-CONTACT-OUTSIDE-FACE` | 실행 중 이름 붙인 접촉 경계 밖의 물체 절점이 강체 면 뒤로 지나감: 물체가 그곳에서 면을 통과했고, 접촉 경계의 틈은 이를 보여 주지 않음. | 표면에 닿는 면의 이름을 쓰거나, 그 면의 접촉 항목을 더하세요 | [mechanics_explicit3d › 실행 뒤](../packages/simcase/mechanics_explicit3d.md#실행-뒤) |
| `W-CONTACT-STEP` | 시간 간격이 풀지 못하는 접촉 설정: 기본값보다 훨씬 큰 벌칙 계수, 또는 한 걸음에 접촉면 가장 짧은 변보다 멀리 움직이는 강체 면. | `contact_penalty_factor`를 기본값 쪽으로 낮추거나, 강체 표면을 더 천천히 움직이세요 | [mechanics_explicit3d › 실행 뒤](../packages/simcase/mechanics_explicit3d.md#실행-뒤) |
| `W-CONTACT-LARGE-SLIDING` | 작은 미끄러짐 2D 접촉에서 종속 절점이 주면 모서리보다 멀리 접선 방향으로 움직임: 면은 기준 형상에서 한 번만 짝지어지므로 sliding: large를 쓸 것. | `"sliding": "large"`로 하세요 | [mechanics_contact2d › 미끄러짐과 마찰](../packages/simcase/mechanics_contact2d.md#미끄러짐과-마찰) |
| `W-CONTACT-NO-PAIRED` | 어느 단계에서도 주면과 짝지어진 종속 절점이 없는 2D 접촉쌍: 주면이 종속면을 마주 보지 않거나 겹치지 않아 힘을 전하지 않음. | 어느 쪽이 주면인지, 두 면이 만나는지 확인하세요. 이 쌍은 힘을 받지 않습니다 | [mechanics_contact2d › 실행과 하중 경로](../packages/simcase/mechanics_contact2d.md#실행과-하중-경로) |
| `W-CONTACT-CIRCLE-SIDES` | 곧은 면이 접촉 폭의 4분의 1보다 긴 굽은 2D 접촉 종속면: 압력이 면을 따르므로 원의 변을 늘릴 것(circle_segment_count). | `mesh.controls`의 `circle_segment_count`를 늘리세요 | [mechanics_contact2d › 미끄러짐과 마찰](../packages/simcase/mechanics_contact2d.md#미끄러짐과-마찰) |
| `W-PENETRATION` | 벌칙 접촉의 침투가 접촉면 크기의 정해진 비율을 넘음. | `contact_penalty_factor`를 두 배로 하고 비교하세요 | [mechanics_explicit3d › 실행 뒤](../packages/simcase/mechanics_explicit3d.md#실행-뒤) |
| `W-EXPLICIT-ENERGY-BALANCE` | 양해법 실행의 에너지 수지 오차가 에너지 척도의 1e-3을 넘음. | 시간 간격을 줄이세요. 접촉이 있으면 `contact_step_limit`을 0.35나 0.25로 하세요 | [mechanics_explicit3d › 실행 뒤](../packages/simcase/mechanics_explicit3d.md#실행-뒤) |
| `W-EXPLICIT-PLASTIC-SHOCK` | 위고니오 탄성 한계의 입자 속도를 넘는 속도 계단이 있는 소성 양해법 실행: 인공 점성이 없어 충격파 뒤의 떨림이 소성 변형률에 고정됨. | 속도를 갑자기 주지 말고 서서히 올리세요. 충격파 뒤의 소성 변형률은 읽지 마세요 | [mechanics_explicit3d › 실행 뒤](../packages/simcase/mechanics_explicit3d.md#실행-뒤) |
| `W-EXPLICIT-COST` | 추정 작업량이 큰 양해법 실행(1e9 요소-걸음 초과; flow.compressible2d는 2e8 셀-걸음 또는 2e5 걸음 초과). | 오래 걸립니다. 되도록 끝 시각을 줄이거나 요소를 키우세요 | [mechanics_explicit3d › 실행 전의 비용](../packages/simcase/mechanics_explicit3d.md#실행-전의-비용) |
| `W-CONTACT-ROTATION` | 큰 미끄러짐 3D 접촉에서 물체가 전체로 돌거나 작은 변형률의 한계를 넘어 휨: 그 응력과 접촉력은 믿을 수 없음. | 이 단계들의 응력과 접촉력을 쓰지 마세요. 움직임을 줄이거나 큰 변형을 푸는 종류를 쓰세요 | [mechanics_contact3d › 대미끄러짐](../packages/simcase/mechanics_contact3d.md#대미끄러짐) |
| `W-CONTACT-SURFACE-EDGE` | 3D 접촉에서 어떤 행의 종속 절점이 강체 면의 옆, 면이 이어졌다면 그 뒤에 있음: 대미끄러짐이면 그곳의 힘이 빠지고, 미소 미끄럼이면 결과는 가장자리 없는 면의 것. | 물체가 모든 단계에서 그 위에 머물도록 강체 면을 넓히세요 | [mechanics_contact3d › 강체 면 옆의 종속 면](../packages/simcase/mechanics_contact3d.md#강체-면-옆의-종속-면) |
| `W-EHL-GRID-EDGE` | 격자가 접촉 안에서 끝남. 압력이 가장자리 전에 사라지지 않음. | 압력이 가장자리에 닿기 전에 사라지도록 격자를 넓히세요 | [elastohydrodynamic_contact › 진단](../packages/simcase/elastohydrodynamic_contact.md#진단) |
| `W-EHL-STARVED` | 입력한 입구가 기름이 충분한 접촉에는 너무 짧거나, 격자 밖의 기름이 하중 일부를 받음. | `inlet_length`를 늘리거나 빼고 기본값을 쓰세요 | [elastohydrodynamic_contact › 진단](../packages/simcase/elastohydrodynamic_contact.md#진단) |
| `W-EHL-RANGE` | 윤활 접촉이 해석기 가정의 범위 밖임. 간격의 기울기, 접촉 폭, 점성 법칙, 또는 분자 두께의 막. | 어느 가정이 깨졌는지 읽으세요. 유막 두께는 어림값으로만 쓰세요 | [elastohydrodynamic_contact › 진단](../packages/simcase/elastohydrodynamic_contact.md#진단) |
| `W-EHL-ROUGHNESS` | 가장 얇은 막이 합성 거칠기의 세 배보다 얇음. 표면이 맞닿거나 맞닿을 수 있음. | 온전한 유막을 기대하지 마세요. 표면을 더 매끄럽게 하거나, 더 진한 오일을 쓰거나, 속도를 높이세요 | [elastohydrodynamic_contact › 진단](../packages/simcase/elastohydrodynamic_contact.md#진단) |
| `W-EHL-FRICTION` | 막의 마찰이 실제 기름의 값이 아님: 두 면이 미끄러지는데 해석기는 기름이 뜨거워지고 전단에 묽어지고 항복하는 것을 뺐거나, 막이 알려진 기름보다 큰 전단을 받음. | `film_friction_force`를 쓰지 마세요. 유막 두께는 그만큼 영향을 받지 않습니다 | [elastohydrodynamic_contact › 열을 뺀 마찰](../packages/simcase/elastohydrodynamic_contact.md#열을-뺀-마찰) |
| `W-EHL-HEAT` | 윤활 접촉의 열이 해석기가 성립하는 범위 밖임. 느린 표면을 따라 흐르는 열, 기름 자료에서 먼 온도 상승, 또는 격자가 해상하지 못한 압력 스파이크의 최대 상승. | 어느 한계를 넘었는지 읽으세요. 압력 스파이크 때문이면 `node_count`를 늘리고, 아니면 온도 상승을 어림값으로 보세요 | [elastohydrodynamic_contact › 진단](../packages/simcase/elastohydrodynamic_contact.md#진단) |
| `W-OIL-EXTRAPOLATED` | 기름의 온도가 점성을 준 두 온도의 범위 밖임. | 접촉 온도를 사이에 두는 두 온도에서 오일의 점도를 적으세요 | [elastohydrodynamic_contact › 기름](../packages/simcase/elastohydrodynamic_contact.md#기름) |

### 적층재와 정전 구동

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-ULTIMATE-LOAD-MESH` | 적층판 손상 경로의 최종 하중은 메시에 따라 달라짐. 더 촘촘한 메시로 다시 확인. | 더 작은 `element_size`와 두 배의 톱니 수로 다시 돌리세요 | [mechanics_laminate › 결과](../packages/simcase/mechanics_laminate.md#결과) |
| `W-TOOTH-COUNT` | 톱니 수가 적으면 적층판의 최대 힘이 너무 낮게 나옴. 두 가지 수로 계산해 외삽. | 톱니 수를 20개 이상으로 두 번 돌리고 외삽하세요 | [mechanics_laminate_damage2d › 결과](../packages/simcase/mechanics_laminate_damage2d.md#결과) |
| `W-STRENGTH-LOWERED` | 파괴 에너지에 비해 큰 삼각형의 강도를 낮춤. 그곳에서는 손상이 너무 일찍 시작됨. | 낮춘 강도가 없어질 때까지 삼각형을 줄이세요 | [mechanics_laminate_damage2d › 결과](../packages/simcase/mechanics_laminate_damage2d.md#결과) |
| `W-CRACK-MESH-LINES` | 섬유를 따라 나지 않은 메시에서 층이 섬유 방향으로 갈라짐. 이런 균열은 에너지를 너무 많이 쓸 수 있음. | 갈라진 층의 섬유를 따라가는 메시를 쓰세요 | [mechanics_laminate_damage2d › 결과](../packages/simcase/mechanics_laminate_damage2d.md#결과) |
| `W-CRACKS-SIDE-BY-SIDE` | 층의 손상이 균열 하나보다 넓음. 균열이 촘촘하거나, 균열이 메시 선을 따라가지 못해 에너지를 너무 많이 쓴 것임. | 힘이 너무 클 수 있다고 보세요. 메시지가 말하는 에너지 몫이 클수록 그렇습니다 | [mechanics_laminate_damage2d › 결과](../packages/simcase/mechanics_laminate_damage2d.md#결과) |
| `W-ULTIMATE-NOT-REACHED` | 힘이 최대값을 지나기 전에 경로가 끝나 최대 힘을 주지 않음. | 힘이 떨어질 때까지 경로를 더 따라가세요 | [mechanics_laminate_damage2d › 결과](../packages/simcase/mechanics_laminate_damage2d.md#결과) |
| `W-WINDOW-ENERGY` | 하중 배수 구간을 주면 여러 삼각형의 강성이 함께 떨어져, 소산 에너지에 많은 균열이 들어갈 수 있음. | 이 실행의 `dissipated_energy`를 쓰지 마세요. 필요하면 `load_factor_window`를 0으로 하세요 | [mechanics_laminate_damage2d › 결과](../packages/simcase/mechanics_laminate_damage2d.md#결과) |
| `W-LAMINATE-DAMAGE-EXPERIMENTAL` | 적층판의 최대 힘 계산은 실험 단계임. 시험과 비교한 오차는 메시지에 있음. | 메시지가 말하는 시험 대비 오차와 함께만 결과를 쓰세요 | [mechanics_laminate_damage2d › 결과](../packages/simcase/mechanics_laminate_damage2d.md#결과) |
| `W-LAMINATE-ENGINE` | 적층 파손 엔진이 이 실행에 대해 경고함. 내용은 메시지에 있음. | 메시지의 글을 읽으세요. 엔진이 한 말입니다 | [mechanics_laminate_damage2d › 결과](../packages/simcase/mechanics_laminate_damage2d.md#결과) |
| `W-ACTUATION-EARLY-INSTABILITY` | 구동되는 고체가 전압의 최댓값보다 먼저 안정성을 잃음. 최댓값은 안전한 한계가 아님. | 전압의 최댓값이 아니라 안정 한계를 쓰세요 | [em_electrostatic_actuation2d › 한계를 먼저 읽기](../packages/simcase/em_electrostatic_actuation2d.md#한계를-먼저-읽기) |
| `W-ACTUATION-CORNERS` | 무른 구동 고체의 표면에 전기장이 특이한 모서리가 있음. 한계가 메시를 따라 수렴하지 않을 수 있음. | 한계가 너무 높을 수 있습니다. 요소 크기를 절반으로 줄여 비교하세요 | [em_electrostatic_actuation2d › 한계는 얼마나 정확한가](../packages/simcase/em_electrostatic_actuation2d.md#한계는-얼마나-정확한가) |
| `W-ACTUATION-ABOVE-LIMIT` | 요청한 전압에 곡선 위의 안정한 상태가 없음. 변위를 내지 않음. | 더 낮은 전압을 요청하세요. 곡선이 일찍 끝났으면 `maximum_travel`을 올리세요 | [em_electrostatic_actuation2d › 한계를 먼저 읽기](../packages/simcase/em_electrostatic_actuation2d.md#한계를-먼저-읽기) |
| `W-ACTUATION-NEAR-LIMIT` | 요청한 전압이 한계에 매우 가까워 작은 오차가 변위에서 크게 증폭됨. | 한계에서 여유를 두세요. 변위는 메시지가 말하는 증폭만큼 부정확합니다 | [em_electrostatic_actuation2d › 한계는 얼마나 정확한가](../packages/simcase/em_electrostatic_actuation2d.md#한계는-얼마나-정확한가) |
| `W-ACTUATION-MESH-MODES` | 구동되는 고체의 어떤 전압에서 고유진동수가 메시의 요소 하나 크기의 운동임. | 메시지가 말하는 모드를 쓰지 마세요. 고체 표면의 메시를 줄이세요 | [em_electrostatic_actuation2d › 고유진동수](../packages/simcase/em_electrostatic_actuation2d.md#고유진동수) |
| `W-ACTUATION-UNJUDGED-MOTION` | 구동되는 고체를 안정하다고 했으나, 메시가 너무 거칠어 판정하지 못한 운동이 이미 강성을 잃음. 한계가 실제보다 높을 수 있음. | 튀어나온 부분마다 요소를 둘 이상 넣고, 고체 옆의 긴 요소를 줄인 뒤 한계를 비교하세요 | [em_electrostatic_actuation2d › 한계를 먼저 읽기](../packages/simcase/em_electrostatic_actuation2d.md#한계를-먼저-읽기) |
| `W-LAYER-SHEAR` | 겹판이나 셸의 심이 너무 물러 판 이론이 맞지 않거나, 층이 shear_correction_factor가 말하는 것보다 더, 또는 덜 전단 변형함. | `shear_correction_factor`를 빼거나, 메시지가 말한 3D 문서로 푸세요 | [mechanics_laminate › 무른 심: 층의 전단 강성](../packages/simcase/mechanics_laminate.md#무른-심-층의-전단-강성) |
| `W-FACE-WRINKLING` | 무른 층 위의 단단한 층이 판 이론에 없는 짧은 파장으로, 이 하중이나 그 가까이에서 좌굴함. | 메시지에 적힌 주름 하중이 더 작으면 그것을 한계로 쓰세요. 아니면 표피를 두껍게 하거나 심재를 더 뻣뻣한 것으로 바꾸세요 | [mechanics_laminate › 겉판의 주름](../packages/simcase/mechanics_laminate.md#겉판의-주름) |
| `W-ACTUATION-MESH` | 구동되는 고체의 한계 전압을 내기에 메시가 너무 거침: 요소를 모두 넷으로 나누면 한계가 더 낮음. | `mesh.element_size`를 반으로 줄이고 한계 전압을 비교하세요. 처음 값은 위험한 쪽으로 틀립니다 | [em_electrostatic_actuation2d › 한계를 내기에 너무 거친 메시](../packages/simcase/em_electrostatic_actuation2d.md#한계를-내기에-너무-거친-메시) |

### 유동

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-PRESCRIBED-FLOW` | 경계를 지나는 풀린 유량이 지정한 속도의 유량과 다름. | 벽을 입구보다 먼저 적고, 벽 가까이의 메시를 줄이세요 | [flow2d › 공유 모서리: prescribed_velocity의 순서가 정함](../packages/simcase/flow2d.md#공유-모서리-prescribed_velocity의-순서가-정함) |
| `W-CREEPING-INERTIA` | 느린 흐름이 뺀 관성이 압력 강하를, 압력을 준 경우에는 유량을 바꿀 만큼 큼. | 같은 `mass_density`로 `flow.navier_stokes2d`나 `flow.navier_stokes3d`를 쓰세요 | [flow2d › 느린 흐름이 빼는 관성](../packages/simcase/flow2d.md#느린-흐름이-빼는-관성) |
| `W-LAMINAR-LIMIT` | 관이나 채널의 레이놀즈 수가 층류 범위를 넘어, 층류 답이 실제 압력 손실이 아닐 수 있음. | 여기서 실제 흐름은 대개 난류입니다. 압력 손실은 난류 모델이나 실측 자료로 구하세요. 2D와 3D의 유동 종류와 그런 유동을 풀거나 쓰는 종류(화학종, 입자, 유체-구조)가 내고, 유체가 곧은 채널 하나이면 켤레 열전달 종류([켤레 열전달](../packages/simcase/conjugate_heat.md#한계) 참고)도 냅니다 | [flow2d › 관과 채널의 레이놀즈 수](../packages/simcase/flow2d.md#관과-채널의-레이놀즈-수) |
| `W-PRESSURE-UNCERTAIN` | 유동의 압력이나 그 압력에서 얻은 힘이 반올림 때문에 믿을 만하지 않음. 몹시 얇은 채널이나 크게 다른 점도가 있을 때 생김. | 압력은 메시지가 말하는 크기까지만 믿으세요. 얇은 부분을 두껍게 하거나 점도 차를 줄이세요 | [flow3d › 결과](../packages/simcase/flow3d.md#결과) |
| `W-ITERATIVE-VISCOSITY-CONTRAST` | 영역의 점도 차이가 커서 반복 유동 풀이의 속도 오차가 직접 풀이 대비 1e-4를 넘게 측정됨. | `solver`를 `"direct"`로 하세요 | [flow3d › 경고](../packages/simcase/flow3d.md#경고) |
| `W-ITERATIVE-STRETCHED-CELLS` | 메시에 반복 유동 풀이를 검증한 범위보다 늘어난 셀이 있음: 수렴하지 못하고 멈출 수 있음. | `solver`를 `"direct"`로 하거나, 변의 길이가 고른 셀을 쓰세요 | [flow3d › 경고](../packages/simcase/flow3d.md#경고) |
| `W-DIRECT-SOLVE-COST` | 이 크기의 직접 풀이는 오래 걸리거나 메모리가 많이 들 것으로 추정됨: 반복 풀이로 끝낼 수 있음. | 메모리나 시간이 모자라면 반복 `solver`나 더 거친 메시를 쓰세요 | [flow3d › 경고](../packages/simcase/flow3d.md#경고) |
| `W-THIN-FILM` | 얇은 막 해석이 모델이나 메시의 한계를 벗어남. 어느 것인지는 메시지에 있음. | 메시지가 말하는 수를 요약의 `validity`에서 그 한계와 비교하세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-FSI-ENERGY` | 비정상 유체–구조 실행의 연성 에너지가 하중이 넣은 것보다 커졌다(고체와 유체의 에너지에 소산과 경계로 나른 운동 에너지를 더해 시작 에너지나 하중의 일과 견줌): 어떤 하중도 주지 않은 에너지가 들어왔고 그것이 변위와 힘에 드러난다. 경고는 쓰는 선택에 맞는 가능한 원인과 울린 단계를 밝힌다. 모는 실행은 정확해도 유입이 오르는 첫 단계들에서 경고할 수 있다. | 오름 안에서 울렸고 실행 뒤쪽의 초과량이 작으면 시작에서 온 것입니다. 그렇지 않으면 같은 이산화의 정적 형상(또는 정지 상태)에서 시작하세요. 일반화 알파만의 문제면 Newmark를, 나중에 커지면 문구가 밝히는 간격(전달의 일이 자라면 더 큰 간격, 모는 실행에서 자라지 않으면 절반)을 쓰세요 | [fsi2d › 에너지 검사](../packages/simcase/fsi2d.md#에너지-검사) |
| `W-FSI-INTERFACE-POWER` | 유체와 고체가 경계면에서 주고받은 일이 어긋남: 연성 에너지가 보존되지 않을 수 있음. | 결과를 쓰기 전에 더 엄격한 `relative_tolerance`, 다른 시간 간격, `spectral_radius` 0.8과 비교하세요 | [fsi2d › 경계면 일률 점검](../packages/simcase/fsi2d.md#경계면-일률-점검) |
| `W-FSI-TIME-STEP` | 시간 간격을 두 배로 하면 과도 유체–구조 실행의 계면 최대 변위가 4 % 넘게 바뀜: 이 간격의 결과는 적어도 그 크기만큼 틀림. 메시지가 주는 더 작은 간격을 쓰기. 최대 처짐만 보며 힘이나 늦은 시각은 보지 않음. | 메시지가 주는 간격을 쓰세요. 그 실행이 `W-FSI-ENERGY`를 내거나 실패하면 그러지 않은 가장 작은 간격을, 갑작스럽거나 빠른 유입이면 더 느리고 매끈한 오름을 쓰세요 | [fsi2d › 시간 간격 검사](../packages/simcase/fsi2d.md#시간-간격-검사) |
| `W-FSI-TIME-STEP-UNCHECKED` | 과도 유체–구조 실행의 시간 간격을 확인하지 못함: 유입이나 움직이는 벽이 갑자기 시작하거나, 두 배 간격의 같은 사례가 실패하거나 커짐. 이 간격의 결과는 확인되지 않음. | 유입에 오름을 주거나, 더 작은 간격의 실행과 결과를 직접 견주세요 | [fsi2d › 시간 간격 검사](../packages/simcase/fsi2d.md#시간-간격-검사) |
| `W-LOW-MACH` | 유동의 마하수가 낮음(0.2 미만). 저마하 보정이 없는 이 기법의 압력 오차는 마하수가 낮을수록 커짐. | 이렇게 느린 흐름에는 비압축성 유동 종류를 쓰세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-SHORT-END-TIME` | 정상 실행의 끝 시각이 유입 속도로 영역을 한 번 지나는 시간보다 짧음: 마지막 상태가 정상이 아닐 수 있음. | `end_time`을 영역을 여러 번 지나는 시간으로 늘리세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-WEAK-SHOCK-LIMITER` | 초기·경계 자료에 약한 충격파가 있는데(두 초기 영역 사이의 압력비, 또는 유입이 이웃 기체로 밀어 넣는 수직 충격파의 압력비가 1.3 미만) 기본(Venkatakrishnan) 제한자를 씀: 약한 충격파가 넘치고 모자람. | `limiter`를 `"barth_jespersen"`으로 하세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-INFLOW-SUBSONIC-EDGES` | 초음속 유입 상태가 경계의 일부 모서리로 음속보다 느린 수직 속도로 들어옴: 아음속 입구가 더 적게 받는 곳에서 모든 변수를 고정함. | 그 경계에 `subsonic_inflow`를 쓰세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-EXTRAPOLATED-INFLOW` | 초음속 유출(외삽 경계)로 기체가 들어옴. 삼각형에서는 정확하지 않음. | 거기에 `subsonic_outflow`를 쓰거나 유입 상태를 주세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-OUTFLOW-PRESSURE-IGNORED` | 아음속 유출을 초음속으로 떠나고 그 압력이 수직 충격파 압력보다 높지 않아, 그곳에서 압력이 효과가 없음. 또는 카벙클 처방을 켠 채 그 압력의 약 1.03배 안에 있어, 충격파가 출구에 붙잡힘. | 초음속 출구면 `supersonic_outflow`를 쓰고, 아니면 메시지가 준 값보다 높은 압력을 주세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-OUTFLOW-BACKFLOW` | 아음속 유출로 기체가 들어옴. | 기체가 나가기만 하도록 출구를 더 멀리 두세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-FLOW-BROKE-UP` | 압축성 실행이 어떤 걸음에서 무너진 것으로 판정되었고(엔트로피나 전엔탈피가 초기 상태와 유입이 주는 범위 밖) 끝까지 그 범위 안으로 돌아옴. 끝에 아음속 유출로 순 유입은 없음(그런 기체가 있는 실행은 거절됨). | 더 작은 Courant 수로 다시 풀어 비교하세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-OUTFLOW-SHOCK-HELD` | 아음속 유출 압력이 미는 충격파가 메시 때문에 출구에 붙잡혔을 수 있음. | 충격파의 위치를 읽지 마세요. 출구를 멀리 두거나 압력을 바꾸세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-INFLOW-CLIPPED` | 아음속 유입의 속도가 일부 모서리-단계에서 0으로 잘림: 안의 기체가 바깥으로 밀어냄. | 유입의 전압력을 내부 압력과 비교하세요 | [compressible_flow2d › 유입·유출 조건의 오용](../packages/simcase/compressible_flow2d.md#유입유출-조건의-오용) |
| `W-MHD-HARTMANN-LAYER` | 액체금속의 Hartmann 층을 가로지르는 격자 칸이 하나보다 적고, 푼 속도도 격자가 성기다고 보임. 메시지에 이 층을 나누는 mesh.controls 항목이 있음. | 메시지가 준 `mesh.controls` 항목을 더하세요 | [mhd2d › 진단](../packages/simcase/mhd2d.md#진단) |
| `W-MHD-SIDE-LAYER` | 액체금속의 측면층을 가로지르는 격자 칸이 둘보다 적고, 푼 속도도 격자가 성기다고 보임. 메시지에 이 층을 나누는 mesh.controls 항목이 있음. | 메시지가 준 `mesh.controls` 항목을 더하세요 | [mhd2d › 진단](../packages/simcase/mhd2d.md#진단) |
| `W-MHD-TURBULENT` | 이 Reynolds 수 또는 Reynolds 수와 Hartmann 수의 비에서는 관로의 흐름이 층류라고 확신할 수 없음. | 이 레이놀즈 수에서 층류 압력 손실을 확실한 값으로 보지 마세요 | [mhd2d › 진단](../packages/simcase/mhd2d.md#진단) |
| `W-MHD-WALL` | 전극들을 잇는 얇은 벽의 전도도가 너무 커서 반올림이 그 전류를 망침. 벽과 전극을 떠 있는 도체 하나로 만들 것. | 벽과 전극을 떠 있는 도체 하나로 만드세요 | [mhd2d › 진단](../packages/simcase/mhd2d.md#진단) |
| `W-MHD-ENGINE` | 자기장 속 액체금속 해석기의 그 밖의 경고. | 메시지의 글을 읽으세요. 엔진이 한 말입니다 | [mhd2d › 진단](../packages/simcase/mhd2d.md#진단) |
| `W-RICHARDS-PONDING` | 침투가 위를 향한 면의 압력 수두를 0 위로 올림: 토양이 그곳의 물을 받지 못해 고일 것이지만 고임은 모델링하지 않고 유속은 그대로 강제로 들어가므로 그곳의 수두는 물리적이지 않음. | 그곳의 수두를 물 깊이로 읽지 마세요. 유량을 줄이거나 그 면의 수두를 정하세요 | [richards2d › 진단](../packages/simcase/richards2d.md#진단) |
| `W-RICHARDS-HEAD-NOT-LEVEL` | 수평이 아닌 변을 따라 하나의 압력 수두를 유지함: 그 변에 고인 물은 높이에 따라 달라지는 수두를 가지므로 이 조건은 고인 물이나 지하수면이 아님. | 변을 수평인 부분으로 나누거나, 뜻하는 조건에 맞는 수두를 주세요 | [richards2d › 진단](../packages/simcase/richards2d.md#진단) |
| `W-RICHARDS-RESOLUTION` | 메시를 한 번 다듬고 시간 간격을 반으로 줄인 같은 문서에서 침투량이나 증발량, 대기 이름의 유출, 또는 정상 해석의 압력 수두가 5 % 넘게 바뀜. 이 메시의 해석은 그 변화의 2–3배쯤 틀릴 수 있음. | 젖음 전선이나 마르는 면의 메시를 줄이고 시간 간격도 줄이세요 | [richards2d › 진단](../packages/simcase/richards2d.md#진단) |
| `W-RICHARDS-STEP-ERROR` | 단계 점검이 돌려준 해석(요청한 단계를 반분한 해석)의 한 양에서 시간 단계 오차를 3 % 넘게 추정함: 추정은 두 해석을 비교한 것이고 답이 틀렸다는 증명이 아니며, 단계 수를 권함. | 경고가 권하는 단계 수쯤으로 늘려 `step_check: true`로 다시 해석하거나, 그 추정으로 목적에 충분하면 `accept`로 인정함. | [richards2d › 단계 점검](../packages/simcase/richards2d.md#단계-점검) |
| `W-RICHARDS-EVAPORATION-RESOLUTION` | 대기 경계가 그에 비해 너무 두꺼운 표면 요소에서 한계 수두까지 말랐음. 증발량이 10 %보다 더 크게 나왔다고 추정됨. | 마르는 면의 요소를 얇게 하거나 `resolution_check`를 켜세요 | [richards2d › 진단](../packages/simcase/richards2d.md#진단) |
| `W-RICHARDS-RUNOFF-NOT-JUDGED` | 대기 경계에서 유출이 생겼으나 resolution_check 없이는 유출을 판단하지 않음: 표면에서 성긴 메시에서는 유출이 너무 작게 나오며(측정한 흙기둥에서 표면 요소 0.05 m 이상이면 수십 퍼센트), 물 수지는 이를 드러내지 않음. | 유출량을 쓰기 전에 `resolution_check`를 켜거나 표면의 메시를 줄이세요 | [richards2d › 진단](../packages/simcase/richards2d.md#진단) |
| `W-RICHARDS-STEP-PEAK` | 시간 표가 해석 단계 안에서 그 단계가 받는 값(단계 평균 유량, 또는 단계 끝에서 읽는 수위·수두)보다 크게 치솟아 그 정점이 보이지 않음. 그곳의 표 시각에 해석 시각을 두십시오. | 표에 있는 시각에 해석 시각을 두세요 | [richards2d › 진단](../packages/simcase/richards2d.md#진단) |
| `W-RICHARDS-SIGN-CHANGE` | 대기 경계의 비 빼기 증발이 해석 단계 안에서 부호를 바꾸며, 그 단계는 둘의 순 평균만 받음. | 비와 증발이 바뀌는 순간에 해석 시각을 두세요 | [richards2d › 진단](../packages/simcase/richards2d.md#진단) |
| `W-SHALLOW-DEPTH` | 깊이가 폭보다 훨씬 크지 않은 2D 유동: 바닥과 천장의 마찰이 들어 있지 않음. | 바닥과 천장이 흐름을 막고 있으면 통로를 3D로 푸세요. 빠진 배수가 메시지에 있습니다. 열려 있으면 `"depth": null`로 적으세요 | [flow2d › 얕은 통로: 2D에는 바닥과 천장이 없습니다](../packages/simcase/flow2d.md#얕은-통로-2d에는-바닥과-천장이-없습니다) |
| `W-PRESSURE-DROP-MESH` | 지정 속도가 벽과 만나는 곳에서 불연속이라, 그 경계의 평균 압력과 압력 강하가 메시를 줄여도 수렴하지 않음. 메시지가 메시를 반으로 줄일 때의 변화를 알림. | 입구의 압력을 쓰지 마세요. 입구에서 떨어진 곳의 압력 기울기를 장에서 구하세요 | [conjugate_heat › 벽 옆 입구의 압력 강하](../packages/simcase/conjugate_heat.md#벽-옆-입구의-압력-강하) |
| `W-MHD-END-FIELD` | 관로가 끝나는 곳에서 자석 끝의 자기장이 아직 한계값에 이르지 않았는데, 그곳의 유동을 완전 발달로 둠. | 자석의 자기장이 관로 안에서 끝값에 이르도록 관로를 늘리세요 | [mhd3d › 자석의 끝](../packages/simcase/mhd3d.md#자석의-끝) |
| `W-MHD-SHORT-DUCT` | 3D 액체금속 관로가 유동이 발달하기 전에 끝남: 압력 강하의 3D 몫 일부가 두 단면 밖에 있음. 메시지에 늘릴 길이가 있음. | 메시지에 적힌 길이만큼 관로를 늘리세요 | [mhd3d › 관로의 길이](../packages/simcase/mhd3d.md#관로의-길이) |
| `W-MHD-FACTORIZATION` | 3D 액체금속 유동의 빠른 분해가 잔차 시험에 못 미쳐, 행을 바꾸는 느린 분해가 답을 냄. | 고칠 것은 없습니다. 결과는 검사를 통과했습니다. 너무 오래 걸리면 관로 방향의 메시를 성기게 하세요 | [mhd3d › 진단](../packages/simcase/mhd3d.md#진단) |
| `W-MHD-MEMORY` | 3D 액체금속 유동에 메모리 여러 GB가 필요함. | 메시지에 적힌 만큼 메모리가 있는지 확인하거나 요소를 줄이세요 | [mhd3d › 진단](../packages/simcase/mhd3d.md#진단) |
| `W-MHD-NEAR-CRITICAL` | 수직 관로의 가열이 임계 가열의 절반을 넘음: 부력이 양쪽의 차이를 메시지에 적힌 배율까지 키움. | 모든 입력에 민감한 결과로 보세요. 변마다 가열을 조금씩 바꾸어 답이 얼마나 움직이는지 보세요 | [mhd_duct_heat2d › 진단](../packages/simcase/mhd_duct_heat2d.md#진단) |
| `W-MHD-AXIAL-CONDUCTION` | 관로를 따른 열전도를 뺐는데, 입구 가까운 자리나 이 Peclet 수에서는 작지 않음. | 메시지에 적힌 거리보다 입구에 가까운 위치의 값을 쓰지 마세요. 페클레 수가 낮으면 관로를 3D로 푸세요 | [mhd_duct_heat2d › 진단](../packages/simcase/mhd_duct_heat2d.md#진단) |
| `W-MHD-OWN-HEAT` | 부력에서 뺀 유동 자신의 줄 발열과 점성 발열이 가열의 5 %를 넘음. | 온도를 쓰기 전에 메시지에 적힌 흐름 자체의 열을 가열량과 비교하세요 | [mhd_duct_heat2d › 진단](../packages/simcase/mhd_duct_heat2d.md#진단) |
| `W-MHD-NOT-DEVELOPED` | 관로의 마지막 자리에서 온도가 아직 발달하지 않음. | 발달한 값이 필요하면 관로를 따라 더 먼 위치를 더하세요 | [mhd_duct_heat2d › 진단](../packages/simcase/mhd_duct_heat2d.md#진단) |
| `W-NOT-STEADY` | 정상 실행이 자리 잡지 않음: 마지막 1/10 동안 어떤 경계의 질량 유량이나 힘이 아직 변하거나, 영역이 아직 질량을 쌓거나, 흐름이 요동하거나, 내부에서 기체가 영역을 한 번 지나는 동안 밀도가 3 % 넘게 변할 속도임. | `end_time`을 늘려 더 진행하세요. 흐름이 진동하면 과도 해석으로 푸세요 | [compressible_flow2d › 정상 상태](../packages/simcase/compressible_flow2d.md#정상-상태) |
| `W-STAGNATION-LOW` | 초음속 흐름이 뭉툭하게(정면으로, 또는 붙은 충격파 한계보다 뭉툭한 코로) 닿는 벽의 정체점이 유입의 Rayleigh pitot 압력보다 3 %(축이나 대칭벽과의 꼭짓점 칸은 5 %, 기운 코는 8 %) 넘게 높거나 낮음, 또는 이 메시에서 확인하지 못함: 거친 메시가 붙잡을 수 있는 틀린 상태(거품, 또는 축을 따른 제트)에 앉아 있을 수 있음. | 정체 압력과 벽의 하중을 쓰지 마세요. 고운 격자가 늘 도움이 되지는 않습니다 | [compressible_flow2d › 정상 상태](../packages/simcase/compressible_flow2d.md#정상-상태) |
| `W-INFLOW-SHOCKED` | 충격파가 초음속 유입에 닿음: 그 옆의 기체가 영역 안으로 초음속이 아니므로, 고정한 유입 상태는 상류의 흐름이 아님(유입을 삼키지 못하는 덕트, 또는 충격파를 밀어내는 배압). 또는 끝에서 초음속 유입 옆의 압력이 처방 압력과 1.2배 넘게 다름(흐름을 따라 놓인 옆면처럼, 안에서 온 충격파나 팽창이 닿음). | 충격파가 영역 안에 머물 수 있도록 더 상류에서 영역을 시작하거나 목을 넓히세요. 옆면이면 충격파가 유출로 나갈 때까지 바깥으로 옮기세요 | [compressible_flow2d › 정상 상태](../packages/simcase/compressible_flow2d.md#정상-상태) |

### 열, 부력, 복사

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-CELL-PECLET-UNSTABILIZED` | 안정화 없이 셀 Péclet 수가 1을 넘음: 해가 진동할 수 있음. | `"stabilization": "supg"`로 하거나 요소를 줄이세요 | [species_transport2d › 한계](../packages/simcase/species_transport2d.md#한계) |
| `W-CELL-PECLET-P1-SUPG` | P1과 SUPG에서 셀 Péclet 수가 1을 넘음: 온도가 휘는 곳에서 정확도를 잃음. | `element_order` 2나 더 작은 요소를 쓰세요 | [conjugate_heat › 결과](../packages/simcase/conjugate_heat.md#결과) |
| `W-TEMPERATURE-OUTSIDE-DATA` | 열원이 허용하지 않는데도 푼 온도가 지정·주변 온도의 범위를 벗어남: 메시가 얇은 층을 풀지 못함. | 온도가 급히 변하는 곳의 요소를 줄이세요 | [buoyant_flow › 진단과 오류](../packages/simcase/buoyant_flow.md#진단과-오류) |
| `W-ENERGY-BALANCE` | 들어오고 나가는 열이 가장 큰 항의 1e-2보다 더 어긋남: 더 고운 메시로 다시 풀어 비교하세요. | 더 작은 `element_size`로 다시 풀고 온도를 비교하세요 | [buoyant_flow › 진단과 오류](../packages/simcase/buoyant_flow.md#진단과-오류) |
| `W-HEAT-DEFECT` | 어떤 걸음에서 경계를 지나 저장된 열이 가장 큰 열 항의 1e-3보다 많이 어긋남(발산 열 결손과 Newton 잔차). 메시지가 그 걸음을 알림. | 더 작은 `element_size`를 쓰고 열량을 비교하세요 | [transient_buoyant_flow › 진단과 오류](../packages/simcase/transient_buoyant_flow.md#진단과-오류) |
| `W-NEWTON-RESIDUAL` | 어떤 걸음에서 자유 온도 행의 잔차가 가장 큰 열 항의 1e-3을 넘음: 그 걸음이 해에서 멀리 멈춤. | 시간 간격을 줄이세요. 메시지가 말하는 걸음은 쓰지 마세요 | [transient_buoyant_flow › 진단과 오류](../packages/simcase/transient_buoyant_flow.md#진단과-오류) |
| `W-NON-BOUSSINESQ` | 유체에서 beta와 가장 큰 \|T - T_ref\|의 곱이 0.1을 넘음: 밀도 변화가 Boussinesq 모델에 비해 너무 큼. | 온도 차를 줄이거나, 닫힌 2D 공간의 이상기체는 `thermal.low_mach_buoyant2d`로 푸세요 | [transient_buoyant_flow › 진단과 오류](../packages/simcase/transient_buoyant_flow.md#진단과-오류) |
| `W-TURBULENCE-LIKELY` | 유체 영역의 Rayleigh 추정이 1e8을 넘음: 정상 층류 모델이 맞지 않을 수 있음. | 정상 층류의 열량을 실제 값으로 보지 마세요 | [transient_buoyant_flow › 진단과 오류](../packages/simcase/transient_buoyant_flow.md#진단과-오류) |
| `W-REST-ABOVE-ONSET` | 아래에서 데운 유체 영역의 Rayleigh 추정이 임계값(1708) 위인데도 정지해 있음: Newton이 보통 불안정한 정지 상태를 찾음. | 실제 유체는 움직입니다. 메시지가 그 상태를 얻는 파이썬 방법을 알려 줍니다 | [buoyant_flow › 진단과 오류](../packages/simcase/buoyant_flow.md#진단과-오류) |
| `W-ROUNDING-RESOLUTION` | 어떤 장의 차이가 절대 수준에서 그 장의 반올림보다 작음(부력 유동의 온도: 대류가 있든 없든 속도가 적어도 대략 eps T0 / dT만큼 틀릴 수 있음, 옆에서 데운 공기 정사각형에서 잼, 벽 열유속이나 체적 열원이 있으면 더 큼; 전기화학의 전위: 대략 eps \|phi\| / dphi까지 풀림). | 속도나 전류를 쓰지 마세요. 준 차이가 수의 정밀도에 비해 너무 작습니다 | [transient_buoyant_flow › 진단과 오류](../packages/simcase/transient_buoyant_flow.md#진단과-오류) |
| `W-BACKFLOW-TEMPERATURE` | 지정 온도가 없는 경계로 유체가 들어옴. | 그 경계에 `prescribed_temperature`를 주거나 경계를 멀리 두세요 | [buoyant_flow › 진단과 오류](../packages/simcase/buoyant_flow.md#진단과-오류) |
| `W-BUOYANT-ENGINE` | 부력 유동 엔진의 그 밖의 경고. 내용은 메시지에 있음. | 메시지의 글을 읽으세요. 엔진이 한 말입니다 | [buoyant_flow › 진단과 오류](../packages/simcase/buoyant_flow.md#진단과-오류) |
| `W-OPEN-BOUNDARY` | 속도 지정도 견인력도 없는 유체 경계 면은 벽이 아니라 열린 경계(견인력 0)임. 메시지가 그 면의 수를 알림. | 유체의 모든 경계에 속도(벽은 [0, 0, 0])나 견인력을 주세요 | [buoyant_flow3d › 진단과 오류](../packages/simcase/buoyant_flow3d.md#진단과-오류) |
| `W-THERMAL-LAYER` | 가열되거나 냉각되는 벽의 유체 셀이 Rayleigh 추정이 주는 열 경계층의, 엔진이 보정한 배수보다 두꺼움. 메시지가 경계층과 가장 두꺼운 벽 셀을 알림. | 가열·냉각 벽에서 더 작은 mesh.element_size로 다시 풀어 비교하세요 | [buoyant_flow3d › 진단과 오류](../packages/simcase/buoyant_flow3d.md#진단과-오류) |
| `W-HYDROSTATIC-LOAD` | 압력이 받쳐 주는 하중이 운동량 행의 척도를 채워 Newton 허용 오차가 더 큰 속도 오차를 허용함. 메시지가 그 비와 오차를 알림. | body_force_density에서 정수압 부분을 빼세요. 중력은 beta (T - T_ref)로 작용합니다 | [buoyant_flow3d › 진단과 오류](../packages/simcase/buoyant_flow3d.md#진단과-오류) |
| `W-RADIATION-THIN` | 광학적으로 얇은 매질에 P1 근사를 씀. | `"method": "discrete-ordinates"`로 하세요 | [participating_radiation2d › 거부와 경고](../packages/simcase/participating_radiation2d.md#거부와-경고) |
| `W-RADIATION-LAYER` | 셀이 매질 속 복사의 경계층에 비해 거침. | 벽과 모서리의 셀을 줄이세요 | [participating_radiation2d › 거부와 경고](../packages/simcase/participating_radiation2d.md#거부와-경고) |
| `W-RADIATION-NEGATIVE` | 풀이한 입사 복사나 방사도가 음수임. | 메시를 줄이세요. 음수인 값은 쓰지 마세요 | [participating_radiation2d › 거부와 경고](../packages/simcase/participating_radiation2d.md#거부와-경고) |
| `W-RADIATION-ENGINE` | 복사 해석기의 그 밖의 경고. | 메시지의 글을 읽으세요. 엔진이 한 말입니다 | [participating_radiation2d › 거부와 경고](../packages/simcase/participating_radiation2d.md#거부와-경고) |
| `W-ENCLOSURE-BALANCE` | 닫혔거나 거의 닫힌 복사 함체가 주변 온도와 주고받는 열이 면들끼리 교환하는 열에 비해 큼: 실제로 작은 틈이 있거나, 거친 메시의 시야 인자 오차임. | 실제로 열린 곳이 있는지 확인하세요. 없으면 형상 계수를 위해 메시를 줄이세요 | [thermal_enclosure_radiation › 결과](../packages/simcase/thermal_enclosure_radiation.md#결과) |
| `W-OPEN-REFERENCE` | 중력 방향으로 높이가 다른 열린 경계가 있고 유체가 기준 온도와 다른 온도로 들어옴: 그 사이의 바깥 유체 정수압 차이가 빠짐. | `reference_temperature`를 바깥 유체의 온도로 적거나 메시지에 적힌 압력 차를 넣으세요 | [transient_buoyant_flow › 열린 경계와 기준 온도](../packages/simcase/transient_buoyant_flow.md#열린-경계와-기준-온도) |
| `W-INLET-CONDUCTION` | 유체가 들어오는 경계의 지정 온도가, 함께 붙잡은 고체나 유체를 통해 열의 큰 몫을 전도로 옮김. | 변에서 유체가 들어오는 부분만 입구로 지정하거나 입구를 더 상류에 두세요 | [conjugate_heat › 입구](../packages/simcase/conjugate_heat.md#입구) |
| `W-INLET-TEMPERATURE` | 고체 옆에 있는 입구 요소에서 유체가 지정 온도가 아니라 일부 고체의 온도로 들어옴. | 가열된 고체보다 앞에서 덕트를 시작하세요. 요소를 줄이는 것으로는 대신할 수 없습니다 | [conjugate_heat › 입구](../packages/simcase/conjugate_heat.md#입구) |
| `W-LOW-MACH-SPEED` | 저마하 기체 유동의 최대 마하수가 0.1을 넘음: 밀도를 균일한 열역학적 압력에서 얻으며, 유동 자신의 압력에 따른 변화(마하수 제곱 정도)는 빠짐. | 크기와 온도를 확인하세요. 기체가 정말 그렇게 빠르면 압축성 종류를 쓰세요 | [low_mach_buoyant_flow › 진단과 오류](../packages/simcase/low_mach_buoyant_flow.md#진단과-오류) |
| `W-LOW-MACH-HYDROSTATIC` | 닫힌 공간의 높이에 걸쳐 기체의 무게가 압력을 열역학적 압력의 1 %보다 많이 바꿈: 그에 따른 밀도 변화와 높은 기둥의 안정한 성층이 빠짐. | 길이 단위를 확인하세요. 정말 그렇게 높다면 기둥의 층이 결과에 빠져 있습니다 | [low_mach_buoyant_flow › 진단과 오류](../packages/simcase/low_mach_buoyant_flow.md#진단과-오류) |
| `W-LOW-MACH-RANGE` | 기체의 온도 차이가 저마하 풀이기를 발표된 해와 비교한 범위를 넘음((T_hot - T_cold) / (T_hot + T_cold)가 0.6 초과). | 결과를 믿기 전에 같은 범위의 측정이나 발표된 사례와 비교하세요 | [low_mach_buoyant_flow › 진단과 오류](../packages/simcase/low_mach_buoyant_flow.md#진단과-오류) |
| `W-PHASE-INEXACT` | 시간 걸음 하나가 받아들여지지 않은 반복 선형 풀이의 Newton 방향을 썼음. 그 걸음은 수렴과 균형 검사를 통과함. | 그 단계는 검사를 통과했으니 결과는 그대로 씁니다. 뒤의 단계가 실패하면 시간 간격을 줄이세요 | [thermal_phase_change3d › 결과](../packages/simcase/thermal_phase_change3d.md#결과) |
| `W-PHASE-BOUNDS` | 풀이한 온도가 열원이나 열유속이 열을 더하거나 빼지 않는 쪽에서 시작·고정·주위 온도의 범위를 벗어남. 메시지가 해당하는 원인을 알림. | 벗어난 크기를 온도 범위와 비교하세요. 중요한 크기면 메시지에 적힌 원인을 따르세요. 먼저 대류 면의 요소를 줄이세요 | [thermal_phase_change3d › 결과](../packages/simcase/thermal_phase_change3d.md#결과) |
| `W-LOW-MACH-HEAT-BALANCE` | 저마하 풀이기에서 경계를 지나는 열이 가장 큰 열 항의 1e-3보다 많이 어긋남: 메시가 유동을 풀지 못하며(Taylor-Hood 발산 결손), 열 유량과 열역학적 압력에 그만한 크기 이상의 오차가 있음. | 요소를 줄이세요. 가열하는 벽과 식히는 벽부터 줄이고 열 유량과 압력을 비교하세요 | [low_mach_buoyant_flow › 진단과 오류](../packages/simcase/low_mach_buoyant_flow.md#진단과-오류) |
| `W-LOW-MACH-GAS-DENSITY` | 유체 부분의 채움 상태(또는 기준 온도에서 주어진 압력)에서 이상기체 밀도 P / (R T)가 0.01에서 100 kg/m^3 밖에 있음: kPa나 bar로 준 압력, 잘못된 기체 상수, 또는 기체로 준 액체. | 압력과 기체 상수의 단위를 확인하세요. 액체라면 밀도가 일정한 부력 유동 종류를 쓰세요 | [low_mach_buoyant_flow › 진단과 오류](../packages/simcase/low_mach_buoyant_flow.md#진단과-오류) |
| `W-HEAT-CAPACITY-RANGE` | 영역의 체적 열용량이 1e2~1e7 J/(m^3 K) 밖에 있음. 단위 실수(J/(kg K)나 J 대신 kJ)일 가능성이 큼. | 체적 열용량을 J/(m^3 K)로 주십시오: 밀도 곱하기 비열이지 J/(kg K)나 kJ가 아님 | [transient_conjugate_heat › 경고](../packages/simcase/transient_conjugate_heat.md#경고) |
| `W-TEMPERATURE-EXCURSION` | 출력 시각의 온도가 초기장, 지정 온도, 주변 온도, 열원이 허용하는 범위를 해석의 허용치보다 크게 벗어남. 거친 메시의 진동일 가능성이 큼. | 온도가 빨리 바뀌는 곳에 더 작은 요소나 `element_order` 2를 쓰고 비교 | [transient_conjugate_heat › 경고](../packages/simcase/transient_conjugate_heat.md#경고) |
| `W-ADVECTED-REGIONS` | 한 속도가 열을 저장하는 모든 영역을 고체까지 움직여 고체가 유동과 함께 실려 감. 영역마다 속도를 주거나 고체에서 0인 속도를 주어야 함. | 영역마다 속도를 주거나(고체는 정지), 고체에서 0인 속도를 주십시오 | [transient_conjugate_heat › 경고](../packages/simcase/transient_conjugate_heat.md#경고) |

### 화학종과 전기화학

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-NEGATIVE-CONCENTRATION` | 풀린 화학종 농도가 어딘가에서 0보다 작다(업윈딩 없는 P1 수송은 아래로 넘칠 수 있다). 전위나 농도가 빨리 변하는 곳의 메시를 촘촘히 한다. 또는 반응의 화학량론 계수 부호가 반대여서 만들어야 할 화학종을 소비할 수 있으니 부호를 확인한다(nu는 산화 반응 n 전자당 생성되는 몰 수). 시간에 따른 실행에서 한 단계가 0보다 뚜렷이 작으면(가장 큰 초기 농도의 -1e-3배 아래) 그 시간 단계에 해가 여럿일 수도 있으니 시간 단계를 줄인다. | 전위나 농도가 급히 변하는 곳의 메시를 줄이세요. 시간 해석이면 간격도 줄이세요 | [species_transport2d › 결과](../packages/simcase/species_transport2d.md#결과) |
| `W-CONCENTRATION-LAYER` | 정상 농도가 요소가 담지 못하는 얇은 층(빠른 반응, 또는 고정된 값을 향한 흐름)에서 바뀜. 수지가 닫혀도 농도와 총 반응량이 틀릴 수 있음. | 메시지가 말하는 자리에 메시지가 준 요소 크기를 쓰세요 | [species_transport2d › 결과](../packages/simcase/species_transport2d.md#결과) |
| `W-CONCENTRATION-RANGE` | 농도가 지정·벌크·초기 농도의 범위를 벗어남. 그쪽에는 화학종을 만들거나 쓰는 것이 없으므로 메시나 시간 단계가 변화를 담지 못한 것임. | 농도가 급히 변하는 곳의 요소를 줄이세요. 요소에 비해 시간 간격이 너무 짧으면 간격을 늘리세요 | [species_transport2d › 결과](../packages/simcase/species_transport2d.md#결과) |
| `W-CONCENTRATION-JUMP` | 농도가 다른 두 경계가 틈 없이 맞닿아, 그곳의 확산 플럭스가 메시에 따라 달라짐. | 두 경계 사이를 띄우거나, 두 유량의 합만 쓰세요 | [species_transport2d › 결과](../packages/simcase/species_transport2d.md#결과) |
| `W-PRESCRIBED-INFLOW` | 경계로 실려 들어온 화학종의 양이 지정한 농도의 양과 다름. | `element_size`를 줄이거나, 맞닿은 모서리에서 두 입구의 농도를 같게 하세요 | [species_transport2d › 결과](../packages/simcase/species_transport2d.md#결과) |
| `W-INFLOW-NO-INLET` | 화학종의 유입 값이 없는 경계로 속도가 들어옴. | 그 경계에 `prescribed_concentration`이나 `mass_transfer`를 주세요 | [species_transport2d › 결과](../packages/simcase/species_transport2d.md#결과) |
| `W-STOICHIOMETRY-SIGN` | 지지 전해질 모드에서 반응이 화학종에 한 방향의 반응 차수와 반대 부호의 화학량론 계수를 준다(nu는 산화 반응 n 전자당 생성되는 몰 수이므로, 환원 반응이 소비하는 화학종은 nu > 0). 그러면 음극이 소비해야 할 화학종을 만든다. 자기 반응을 가속하는 생성물은 일부러 이런 부호를 가지므로 accept로 확인한다. | 부호를 확인하세요. 환원 반응이 소모하는 화학종의 수는 양수입니다. 생성물이 자기 반응을 빠르게 하는 경우에는 받아들이세요 | [electrochemistry2d › 물리 키](../packages/simcase/electrochemistry2d.md#물리-키) |
| `W-ELECTRONS-MISMATCH` | 지지 전해질 모드에서 반응의 나열한 화학종에 대한 z nu의 합이 전자 수와 다르다. 전자 수를 빠뜨리면(기본값 1) 반응한 몰당 전류가 절반이나 두 배가 되고, nu를 두 배로 쓰면 화학종이 두 배 빠르게 움직인다. 다른 이온을 화학종으로 나열하지 않은 반응은 정당한 예외이므로 accept로 확인한다. | `electrons`를 적으세요. 기본값은 1입니다. 목록에 없는 다른 이온이 반응에 있으면 경고를 받아들이세요 | [electrochemistry2d › 물리 키](../packages/simcase/electrochemistry2d.md#물리-키) |
| `W-REACTION-NO-SPECIES` | 3차 전극 반응이 stoichiometry에 화학종을 하나도 적지 않는다(또는 모든 nu가 0). 그 전류는 화학종을 옮기지 않으므로 전극의 농도가 변하지 않고 전류가 한계에 이르지 않는다. | 반응하는 화학종을 `stoichiometry`에 적으세요 | [electrochemistry2d › 물리 키](../packages/simcase/electrochemistry2d.md#물리-키) |
| `W-REACTION-CONCENTRATION-INDEPENDENT` | 3차 전극 반응의 전류가 어떤 농도에도 의존하지 않는다(산화·환원 차수가 없거나 선형 반응 속도). 반응 화학종이 고갈되어도 전류가 줄지 않고 한계 전류가 없다. | 화학종이 바닥날 수 있으면 반응에 `anodic_orders`나 `cathodic_orders`를 주세요 | [electrochemistry2d › 물리 키](../packages/simcase/electrochemistry2d.md#물리-키) |
| `W-RICHARDS-SOLUTE-NEGATIVE` | 용질 농도가 가장 큰 값의 1e-3보다 더 아래로 내려감. 잘라내지 않음. | 전선의 요소를 줄이거나 풍상 차분을 쓰고 유출량을 비교하세요 | [richards2d › 용질](../packages/simcase/richards2d.md#용질) |
| `W-RICHARDS-SOLUTE-RANGE` | 증발이나 녹는 퇴적이 농도를 올릴 수 없고 붕괴가 내릴 수 없는 곳에서 용질 농도가 초기·유입·지정 값의 범위를 벗어남: 기법이 넘어섬. | 전선의 요소를 줄이거나 풍상 차분을 쓰세요 | [richards2d › 용질](../packages/simcase/richards2d.md#용질) |

### 전자기장, 파동, 소리

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-POTENTIAL-JUMP` | 전위가 다른 두 경계가 틈 없이 맞닿아, 그곳의 전하나 전류가 메시에 따라 달라짐. | 두 도체 사이를 띄우거나 하나로 만드세요 | [em_electroquasistatic2d › 경고](../packages/simcase/em_electroquasistatic2d.md#경고) |
| `W-QUASISTATIC` | 이 주파수와 크기에서는 모델이 빼놓은 자기 유도나 파동 전파가 영향을 줌. | 와전류나 전파 해석 종류를 쓰거나 주파수를 낮추세요 | [em_electroquasistatic2d › 경고](../packages/simcase/em_electroquasistatic2d.md#경고) |
| `W-PORT-NEAR` | 포트가 불연속에 너무 가깝습니다. 고차 모드가 포트에 닿아, 메시가 고와도 산란 계수가 틀릴 수 있습니다. | 포트 쪽의 빈 도파로나 선로를 메시지가 준 만큼 늘리세요 | [em_driven3d › 포트가 유전체에서 충분히 먼가?](../packages/simcase/em_driven3d.md#포트가-유전체에서-충분히-먼가) |
| `W-STATIC-MODES` | 파장이 상자의 차단 파장에 있어 정적 해가 모드에 섞일 수 있음. | 파장이 상자의 차단에서 벗어나게 상자 크기를 조금 바꾸세요 | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |
| `W-MOVING-PECLET` | 움직이는 도체가 1을 넘는 요소 자기 Péclet 수로 풀림(accept_peclet): Galerkin 해가 진동하거나 일부 양이 틀릴 수 있음. | 그 수가 1보다 작아질 때까지 운동 방향의 요소를 줄이세요 | [em_moving_conductor3d › μr ≠ 1과 회전체의 규칙](../packages/simcase/em_moving_conductor3d.md#μr--1과-회전체의-규칙) |
| `W-MOVING-RESOLUTION` | 이 메시에서 운동이 풀리지 않음(요소 Peclet 수 0.25 초과 또는 운동 표피층에 셀 4개 미만): 끌림이 너무 클 수 있음(측정: Peclet 0.38에서 +10.8 %, 0.70에서 +21.5 %). | 끌림 힘을 쓰기 전에 운동 방향의 메시를 줄이세요 | [em_moving_conductor3d › 한계](../packages/simcase/em_moving_conductor3d.md#한계) |
| `W-MOVING-SKIN-CELLS` | 움직이는 도체의 추정 표피층이 두 셀보다 적음. | 표피층에 셀을 둘 이상 넣으세요 | [em_moving_conductor3d › μr ≠ 1과 회전체의 규칙](../packages/simcase/em_moving_conductor3d.md#μr--1과-회전체의-규칙) |
| `W-MOVING-FLUX-WALL-EXIT` | 움직이는 도체가 자속 벽으로 도메인을 나감: 거기에 얇은 층이 생기므로 그 면은 자연 조건으로 두어야 함. | 물체가 영역을 나가는 면은 자연 조건으로 두세요 | [em_moving_conductor3d › μr ≠ 1과 회전체의 규칙](../packages/simcase/em_moving_conductor3d.md#μr--1과-회전체의-규칙) |
| `W-MOVING-WALL-IMAGE` | 움직이는 투자성 몸이 자속 벽에 가까움: 벽의 상이 자화를 바꿀 수 있음. | 자속 벽을 물체에서 더 멀리 두세요 | [em_moving_conductor3d › μr ≠ 1과 회전체의 규칙](../packages/simcase/em_moving_conductor3d.md#μr--1과-회전체의-규칙) |
| `W-MOVING-LORENTZ-ONLY` | 움직이는 몸의 비투자율이 1이 아님: 힘과 토크는 자화에 걸리는 힘이 빠진 로런츠 부분 J x B뿐임. | 투자율이 있는 물체의 힘을 전체 힘으로 쓰지 마세요 | [em_moving_conductor3d › μr ≠ 1과 회전체의 규칙](../packages/simcase/em_moving_conductor3d.md#μr--1과-회전체의-규칙) |
| `W-MOVING-COINCIDENT-FACES` | 절점을 공유하지 않고 다른 경계면 위에 놓인 경계면이 있음: 풀이는 그곳을 n x H = 0인 틈으로 봄; 몸이 맞닿으면 절점을 합칠 것. | 물체가 닿아 있으면 절점을 합치세요 | [em_moving_conductor3d › μr ≠ 1과 회전체의 규칙](../packages/simcase/em_moving_conductor3d.md#μr--1과-회전체의-규칙) |
| `W-MOVING-AXIAL-FIELD` | 회전체의 축에 나란한 인가 자기장이 메시 때문에 생기는 손실을 냄: 나머지의 5 %를 넘음. | `applied_flux_density`에서 축 방향 성분을 빼세요 | [em_moving_conductor3d › 한계](../packages/simcase/em_moving_conductor3d.md#한계) |
| `W-MOVING-BODIES` | 운동 항목의 영역이 떨어진 몸 여럿이며 한 운동으로 모두 움직임; 층 이름을 대거나 몸마다 영역을 따로 줄 것. | 층 하나의 이름을 쓰거나 물체마다 영역을 따로 주세요 | [em_moving_conductor3d › 키](../packages/simcase/em_moving_conductor3d.md#키) |
| `W-MOVING-ENGINE` | 움직이는 도체 엔진이 이 종류에 코드가 없는 문장으로 경고함; 엔진의 문장을 그대로 둠. | 메시지의 글을 읽으세요. 엔진이 한 말입니다 | [em_moving_conductor3d › μr ≠ 1과 회전체의 규칙](../packages/simcase/em_moving_conductor3d.md#μr--1과-회전체의-규칙) |
| `W-BOUNDARY-LAYER-RANGE` | 벽이 음향 경계층 벽 조건의 적용 한계에 가까움. | `boundary_layer` 벽 모델 대신 메시로 층을 나누세요 | [acoustics_thermoviscous2d › 어떤 벽 모델을 쓸까](../packages/simcase/acoustics_thermoviscous2d.md#어떤-벽-모델을-쓸까) |
| `W-TRANSMISSION-END` | 음향 투과 손실이 보통의 값이 아님: 끝이 반사하거나, 들어온 것보다 큰 파워가 나가거나, 끝의 소리가 평면파가 아님. | 먼 끝에 기체의 임피던스 ρc를 주고, 거기에 다른 음원을 두지 마세요 | [acoustics_thermoviscous2d › 결과](../packages/simcase/acoustics_thermoviscous2d.md#결과) |
| `W-AVALANCHE-BREAKDOWN` | 풀이 뒤, 어떤 바이어스 점에서 충돌 이온화의 증배 추정이 1e3을 넘음: 사태 항복을 넘은 점이며, 그곳의 전류는 직렬 저항과 공간 전하가 정하고 Chynoweth의 국소 모형은 적용 범위 밖임. | 이름이 나온 첫 바이어스 점보다 낮은 점만 쓰세요. 항복을 지난 뒤에는 모델이 맞지 않습니다 | [semiconductor2d › 물리 키](../packages/simcase/semiconductor2d.md#물리-키) |
| `W-AVALANCHE-CONTACT` | 풀이 뒤, ohmic 접촉 옆에서 충돌 이온화에서 빠진 요소의 alpha h가 1e-2를 넘음: 공핍 영역이 접촉에 닿아(도달 관통) 그곳의 증배가 세어지지 않음. | 접촉을 접합에서 멀리 옮기거나 바이어스를 낮추세요. 공핍 영역이 접촉에 닿기 전에 끝나야 합니다 | [semiconductor2d › 물리 키](../packages/simcase/semiconductor2d.md#물리-키) |
| `W-POROUS-RANGE` | 다공성 흡음재가 모델의 적용 범위 밖에 있음. | 흐름 저항률의 단위를 확인하세요. 맞다면 그 진동수를 포함하는 모델을 쓰세요 | [acoustics_porous_regions › 경고와 거절](../packages/simcase/acoustics_porous_regions.md#경고와-거절) |
| `W-POROUS-FRAME` | 진동할 수 있는 벽이, 골격이 벽을 따라 움직이지 않는 모델의 다공성 흡음재에 닿아 있음. | 벽이나 막이 흡음재에 붙어 있으면 움직이는 골격을 쓰세요. 얹혀 있기만 하면 경고를 받아들이세요 | [acoustics_porous_regions › 경고와 거절](../packages/simcase/acoustics_porous_regions.md#경고와-거절) |
| `W-ABSORPTION-PLANE-WAVE` | 평면파가 아닐 수 있는 곳에서 흡음 계수를 구함. | 구동 경계를 흡음재에서 더 멀리 두고 첫 횡모드보다 낮은 진동수에 머무르세요. 메시가 거칠면 먼저 촘촘히 하세요 | [acoustics_porous_regions › 결과](../packages/simcase/acoustics_porous_regions.md#결과) |
| `W-PERFORATED-PLATE-RANGE` | 타공판이 모델의 적용 범위 밖에 있음. | 구멍 지름, 개구율, 두께를 확인하세요. 범위 밖이면 결과를 어림값으로 보세요 | [acoustics_perforated_plates › 경고와 거부](../packages/simcase/acoustics_perforated_plates.md#경고와-거부) |
| `W-PERFORATED-PLATE-RIM` | 3D 문서의 타공판이나 스크린이 기체 안에서 끝나며, 거기서는 선형 요소가 부정확함. | 판이 벽에 닿게 하거나 테두리 둘레를 촘촘히 하고 비교하세요 | [acoustics_perforated_plates › 3차원](../packages/simcase/acoustics_perforated_plates.md#3차원) |
| `W-PERFORATED-PLATE-LEVEL` | 소리가 커서 타공판 구멍의 제트가 저항을 늘리는 수준임. | 음압을 낮추거나, 흡음 결과를 작은 소리에만 쓰세요 | [acoustics_perforated_plates › 큰 소리](../packages/simcase/acoustics_perforated_plates.md#큰-소리) |
| `W-SATURATION` | 상대 투자율을 100 이상의 상수로 준 재료의 자속 밀도가 2 T를 넘음. 거의 모든 강자성 재료가 포화하는 값이라, 실제 자기장·인덕턴스·힘은 훨씬 작을 수 있음. | 철에 `bh_model`을 주세요 | [em_magnetostatics2d › 포화를 넘은 철](../packages/simcase/em_magnetostatics2d.md#포화를-넘은-철) |
| `W-MODE-WINDOW` | 도파관 모드 해석의 상자가 작음: 벽이 모드의 굴절률을 바꾸거나, 갇힌 모드를 클래딩 굴절률 아래로 밀어냈을 수 있음. | 상자를 넓히고 굴절률을 비교하세요 | [waveguide_tutorial › 실행이 셈하는 것](../packages/simcase/waveguide_tutorial.md#실행이-셈하는-것) |
| `W-SLOW-COUPLING` | 고체와 둘레 유체 사이의 반복이 많이 걸림. | 결과는 그대로 씁니다. 다음 실행을 줄이는 방법이 메시지에 있습니다 | [mechanics_vibroacoustic_exterior3d › 경고](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#경고) |
| `W-POINT-NEAR-SURFACE` | 관측점이 그곳 요소의 길이보다 표면에 더 가까움. | 점을 표면에서 요소 하나 이상 떨어뜨리거나 그곳의 요소를 줄이세요 | [mechanics_vibroacoustic_exterior3d › 경고](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#경고) |
| `W-EXTERIOR-ACOUSTICS` | 무한 유체 속 고체의 풀이기가 경고함. | 메시지의 글을 읽으세요 | [mechanics_vibroacoustic_exterior3d › 경고](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#경고) |
| `W-ABSORBING-GUIDE` | 흡수면이 도파관의 끝에 있어 어떤 메시에서도 모드의 일부를 반사함: 도파관은 포트로 끝낼 것. | 흡수면 대신 포트로 도파관을 끝내세요 | [wave_cells › 도파관 끝의 흡수면](../packages/galerkin/wave_cells.md#도파관-끝의-흡수면) |
| `W-CHARGE-NOT-JUDGED` | 정전 용량 행렬 없이 반복으로 푼 정전기 해석에서, 일부 도체의 전하에 메시가 충분한지 판단하지 않음. | `capacitance_matrix`를 요청하세요. 그러면 모든 전하를 판정합니다 | [em_electrostatics3d › 경고: 거친 메시](../packages/simcase/em_electrostatics3d.md#경고-거친-메시) |
| `W-LAYER-RETURN` | 파의 일부가 정합층에서 되돌아옴: 층의 세기에 따라 산란 계수가 0.02 넘게 바뀜. | 층을 두껍게 하거나 장애물에서 더 멀리 두세요. 메시지의 수로 결과를 고치지 마세요 | [em_driven3d › 정합층: 도파관이 이어지거나 공간으로 열릴 때](../packages/simcase/em_driven3d.md#정합층-도파관이-이어지거나-공간으로-열릴-때) |

### 모든 풀이

| 코드 | 뜻 | 할 일 | 자세히 |
|---|---|---|---|
| `W-ENGINE` | 해석기나 그 아래 라이브러리가 따로 코드가 없는 경고를 냄. 메시지가 그 경고임. | 메시지의 글을 읽으세요. 받아들일 때는 경고의 클래스나 글의 일부를 적습니다 | [document_format › 진단](../packages/simcase/document_format.md#진단) |
| `W-FIT-CORRELATED` | 맞춘 곡선의 잔차가 행 순서로 상관되어 있음: 잡음이 상관되어 있거나 모델이 매끄러운 추세를 놓치며, 그때 구간은 너무 좁음. | 잔차를 줄 순서로 그려 보세요. 매끄러운 흐름이 보이면 모델에 빠진 것이 있습니다. 아니면 구간이 실제보다 좁다고 보세요 | [fit › 행 순서로 상관된 잔차](../packages/simcase/fit.md#행-순서로-상관된-잔차) |
| `W-UNCERTAINTY-SURROGATE` | 불확도 spec의 델타 방법이 출력이 휘거나 중심 근처에서 기울기가 바뀌는 곳에서 일차일 뿐이거나 표본과 어긋남: 입력을 표본 추출할 것. | 입력을 표본으로 뽑아 풀고 그 표본의 퍼짐을 쓰세요 | [uncertainty › 대리 모델: 델타 방법](../packages/simcase/uncertainty.md#대리-모델-델타-방법) |
| `W-PHASE-FIELD-STORAGE` | 저장 필드가 maximum_saved_bytes의 4분의 1을 넘을 것으로 추정되는 상장 실행. | `load_factors`를 줄이거나 `save_history`를 `"damage"`나 `"none"`으로 하세요 | [mechanics_phase_field_fracture3d › 풀이 전의 크기와 비용](../packages/simcase/mechanics_phase_field_fracture3d.md#풀이-전의-크기와-비용) |
| `W-PHASE-FIELD-COST` | 사면체가 50,000개를 넘거나 균열 개시 단계가 1시간을 넘을 것으로 추정되는 상장 실행. | 먼저 메시를 거칠게 하고 하중 계수를 줄여 풀어 보세요. 균열을 따라서만 요소를 작게 두세요 | [mechanics_phase_field_fracture3d › 풀이 전의 크기와 비용](../packages/simcase/mechanics_phase_field_fracture3d.md#풀이-전의-크기와-비용) |
| `W-PHASE-FIELD-ENGINE` | 상장 엔진이 이 실행에 대해 경고함. 그 내용은 메시지에 있음. | 메시지의 글을 읽으세요 | [mechanics_phase_field_fracture3d › 실행](../packages/simcase/mechanics_phase_field_fracture3d.md#실행) |
| `W-CHECK-FAILED` | 실행 뒤의 검사(다시 풀어 보는 검사, 또는 풀린 흐름을 읽는 검사)가 실패함. 결과는 그대로이며 그 검사는 되지 않음. | 검사하지 못한 결과입니다. 더 촘촘한 메시로 다시 풀어 비교하거나, 경고가 말한 수를 손으로 견주세요(층류 한계면 ρ v D_h / μ와 2300) | [document_format › 교차 검사와 extent 줄](../packages/simcase/document_format.md#교차-검사와-extent-줄) |

### 아직 나지 않는 코드

등록되어 있지만 아직 어느 문서 실행도 내지 않는 코드입니다. 이 경고가 없다고 검사를 통과한 것이 아닙니다.

`W-TIME-SCALE`, `W-WIEDEMANN-FRANZ`, `W-SOUND-SPEED`, `W-DATUM-FAR`, `W-LIBRARY-RATIO`, `W-ANISOTROPY-MISSING`, `W-STRAIN-LARGE`, `W-TEMPERATURE-RANGE`, `W-EFFECTIVE-INDEX-RANGE`.
