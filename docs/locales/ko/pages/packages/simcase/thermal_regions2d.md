# 재료 영역이 있는 열전도 문서

[English original](../../../../../packages/simcase/thermal_regions2d.md)

`geometry`에 `background`나 `shapes`가 있는 `thermal.steady2d`·`thermal.transient2d`
문서는 여러 재료를 기술합니다. 전자기 문서와 같은 기하를 씁니다: 이름 있는 도형마다 재료 이름을 달고,
배경 위에 순서대로 그립니다(나중 도형이 앞 도형을 자릅니다). 열 물성은 `materials` 표에서
옵니다. 메시는 모든 영역 경계를 따릅니다. headless API와 CLI가 이 문서를 실행하며,
Studio도 영역 한도 안에서 검증·실행·표시합니다(아래 한계 참고). 영역 문서는
[형식 0.3](document_format.md)입니다. 모든 값에 단위를 함께 쓰고 키는 등록부 물리량 이름이며,
형식 0.2 영역 문서는 이름으로 거부합니다(`E-FORMAT`).

`background`/`shapes`가 없는 사각형 문서는 [원래 계약](thermal_steady2d.md)과
[경계 확장](thermal_steady_boundary2d.md)을 그대로 따릅니다.

## 예제

배포 예제 `thermal_regions`(`examples/simcase/thermal_regions.json`,
`simcase example thermal_regions`)는 단열재 안의 강판에 구리 히터가 박혀 있고, 아랫면은
고정 온도, 윗면은 대류로 식는 문제입니다.

```json
{
  "openphysics": "0.3",
  "name": "Heated steel plate in insulation",
  "geometry": {
    "length_unit": "mm",
    "depth": null,
    "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 20},
    "background": {"material": "insulation"},
    "shapes": [
      {"name": "plate", "type": "rect", "x": 5, "y": 5, "w": 30, "h": 6, "material": "steel"},
      {"name": "heater", "type": "circle", "cx": 20, "cy": 8, "r": 2, "material": "copper", "element_size": "0.5 mm"}
    ]
  },
  "materials": {
    "steel": {"thermal_conductivity": "45 W/(m K)", "source": "document value"},
    "copper": {"thermal_conductivity": "400 W/(m K)", "source": "document value"},
    "insulation": {"thermal_conductivity": "0.04 W/(m K)", "source": "document value"}
  },
  "physics": {"heat1": {
    "type": "thermal.steady2d",
    "heat_source_density": {"heater": "5000000 W/m^3"},
    "prescribed_temperature": {"bottom": "300 K"},
    "convection": {"top": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "295 K"}}
  }},
  "mesh": {"element_size": "2 mm", "minimum_angle": "28 deg"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```bash
simcase validate examples/simcase/thermal_regions.json
simcase run examples/simcase/thermal_regions.json -o heated_plate
```

## 예제: 핀이 있는 방열판

핀 사이의 틈은 빈 피처(`"material": null`)입니다. 그 테두리가 경계 `outer`이므로, `outer`에 대류 하나를 주면 핀의
옆면과 핀 사이의 바닥이 모두 식습니다. 가장 바깥 옆면은 `left`와 `right`, 핀 끝은 `top`입니다.

```json
{
  "openphysics": "0.3",
  "name": "Heat sink with three fins",
  "geometry": {"version": 1, "components": {"sink": {
    "dimension": "2d", "length_unit": "mm", "depth": "60 mm",
    "domain": {"xmin": 0, "xmax": 26, "ymin": 0, "ymax": 30},
    "background": {"material": "physmat:aluminum"},
    "features": [
      {"name": "gap1", "type": "rect", "x": 2, "y": 5, "w": 10, "h": 25, "material": null},
      {"name": "gap2", "type": "rect", "x": 14, "y": 5, "w": 10, "h": 25, "material": null}]}}},
  "physics": {"heat": {
    "type": "thermal.steady2d",
    "inward_heat_flux": {"bottom": "5000 W/m^2"},
    "convection": {
      "outer": {"heat_transfer_coefficient": "25 W/(m^2 K)", "ambient_temperature": "25 degC"},
      "left": {"heat_transfer_coefficient": "25 W/(m^2 K)", "ambient_temperature": "25 degC"},
      "right": {"heat_transfer_coefficient": "25 W/(m^2 K)", "ambient_temperature": "25 degC"},
      "top": {"heat_transfer_coefficient": "25 W/(m^2 K)", "ambient_temperature": "25 degC"}}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

바닥판 아랫면이 가장 뜨겁고, 7.8 W에서 326.86 K(53.7 °C)입니다. 핀 방정식으로 손계산해 확인하세요. 둘레 P, 단면적 A인
핀에서 m = √(hP/(kA))로 두면 이 핀의 효율은 97.7 %입니다(끝면 대류 포함). 핀 셋과 그 사이 바닥, 바닥판 양 끝을 더하면
326.77 K로 0.1 K 낮습니다. 다른 방열판이라면 h를 팬이나 자연 대류의 값으로 바꾸세요. 답은 k보다 h에 훨씬 크게 좌우됩니다.

## 입력

- `geometry.length_unit`: domain과 도형 숫자의 단위입니다(모든 형식 0.3 기하처럼 숫자만 씀).
  `geometry.depth`: `"40 mm"` 같은 길이, 또는 깊이 1 m당 결과이면 `null`.
- `geometry.domain`: 사각형. 네 변이 경계 태그 `left`, `right`, `bottom`, `top`입니다.
- `geometry.background`: `material`과 선택 `element_size`(`"0.5 mm"` 같은 길이). 배경 영역 이름은
  `background`입니다.
- `geometry.shapes`: `rect`(`x`, `y`, `w`, `h`), `circle`(`cx`, `cy`, `r`), `polygon`
  (`points`, `[x, y]` 세 개 이상, 자기 교차 없음)의 목록. 각각 고유한 비어 있지 않은
  `name`(`background` 제외), `material`, 선택 `element_size`를 가지며 다른 키는 받지 않습니다.
  도형은 영역 안으로 잘립니다. 영역 밖에 있거나 영역 면적의 1e-12보다 작은 도형은 거부합니다(전자기
  문서는 실행 기록에 아무 말 없이 버림). 나중 도형에 완전히 덮인 도형은 삼각형이 없으며 실행 기록에
  이름이 나옵니다. 자르고 남은 면적 0인 조각(도형이 영역이나 다른 도형에 바깥에서 닿기만 한 곳)은
  메시하지 않습니다.
- `materials`: `{재료 이름: {...}}`. 사용하는 모든 재료에 `thermal_conductivity` > 0(`"45 W/(m K)"` 같은 값,
  필수; 정상·과도 열전도는 [온도 표](thermal_conductivity_table.md)도 읽음), `volumetric_heat_capacity` > 0(과도 열전도에 필수), 선택 `source` 메모. 표는 영역 기계·영역 전기
  전도와 공유하므로 `youngs_modulus`, `poisson_ratio`, `linear_expansion_coefficient`,
  `electrical_conductivity`도 있으면 받아 검사합니다. 열이 읽지 않는 물성은 `I-UNUSED-PROPERTY`(검사만 하고
  쓰지 않음)로 알립니다. 사용하는 로컬 재료는 모두 여기 정의해야 합니다(`E-MATERIAL-UNKNOWN`,
  `E-PROPERTY-MISSING`). 쓰지 않는 재료는 허용합니다.
- **라이브러리 재료(정상 열전도).** 정상 열전도 문서의 영역은 physmat이 `thermal_conductivity`를 상수 하나로
  주는 라이브러리 재료 `"physmat:<Name>"`을 쓸 수 있습니다. Si 148, SiO2 1.38, GaAs 55, Al2O3 35,
  Si3N4 20, Au 317, Ag 429 W/(m K)입니다. 이 값은 **300 K 핸드북 상숫값**이며 온도를 따라 바뀌지 않습니다.
  온도 상승이 크면 자기 값으로 로컬 기록을 쓰십시오(또는 정상 열전도가 읽는
  [온도 표](thermal_conductivity_table.md)). summary는 참조 이름 아래에 값을 적습니다(`material physmat:Si: thermal_conductivity
  148 W/(m K) (physmat, constant 300 K handbook value)`). physmat이 전도도를 온도 모델로 주거나(Cu, Al)
  주지 않는(vacuum, standard_air, …) 라이브러리 재료는 이름을 밝혀 `E-PROPERTY-MISSING`입니다. 출처가
  온도를 밝히지 않은 기록(Si3N4, Au, Ag)은 `I-DATUM-ASSUMED`도 받습니다. 출처가 있는 열·기계 레코드
  (`"physmat:copper"`, `"physmat:fr4_through_thickness"`, …;
  [physmat](../physmat/overview.md#열기계-물성-레코드-출처-있음-29315-k))는 293.15 K의 상수와 상대 불확도를 주며
  summary에 함께 나옵니다(`thermal_conductivity 396.9 W/(m K) (physmat, constant at 293.15 K, relative
  uncertainty 1.0%)`). 온도 법칙이 없다는 한계는 같고, 같은 숫자를 로컬 기록에 적은 문서와 결과가 비트 단위로 같습니다.
  광학을 읽는 문서는 이 레코드를 거부합니다(`E-CONTRACT`: 광학 모델 없음). 과도 열전도는 라이브러리 재료를
  읽지 않습니다(라이브러리가 주지 않는 `volumetric_heat_capacity`도 필요하기 때문입니다).
- `physics.<name>`: `type`, `heat_source_density`(`"5e6 W/m^3"` 같은 값 하나, 또는 `{영역 이름: 값}`이며
  적지 않은 영역은 0; 모르는 영역은 `E-SELECTION-UNKNOWN`), 사각형 문서와 같은 변 규칙의
  `prescribed_temperature`, `inward_heat_flux`, `convection`(`heat_transfer_coefficient`,
  `ambient_temperature`)(모서리 충돌 거부, 온도 고정 변이나 양의 대류 고정 필요, 온도 고정 변에 자연 조건
  금지). 정상 문서는 `radiation`과 `natural_convection`도 받습니다([복사와 자연대류](#복사와-자연대류)).
  조건이 없는 변은 단열이며 `physics.<name>.inward_heat_flux.<side>`에서 `I-DEFAULT-BOUNDARY`로 한 번
  알립니다. 여기의 `thermal_conductivity`는 거부합니다(`materials`에서 옴).
  [버전 1 형상 블록](geometry_document.md)은 더 많은 경계에 이름을 붙일 수 있습니다([이름 붙은 경계](#이름-붙은-경계)).
- `mesh`: `element_size`(길이, 필수), `minimum_angle`(기본 `"28 deg"`, 최대 33도);
  `element_count_limit`(기본 600000)보다 추정 요소 수가 큰 메시는 거부합니다(`E-MESH-ESTIMATE`).
  `subdivision_count`는 거부합니다. `em.modes2d`만 읽는 `grading`은 쓰지 않으며 경고
  `W-MESH-INPUT-UNUSED`를 냅니다. 버전 1 블록은 `mesh.controls`(선택마다 `element_size`,
  `refinement_distance`, `circle_segment_count`)를 더할 수 있습니다.
- `study` `{"type": "single"}`; `results.plots`는 false여야 합니다. `results.mesh_check`(정상 열, 축대칭 제외)는 문서를 더 고운
  메시에서 다시 풉니다: [메시가 충분히 고운가?](mesh_check.md).

Reader는 모든 기본값을 `defaults_applied`에, 읽은 모든 값을 `resolved_inputs`(쓴 글, SI 값, 단위)에
기록합니다.

메시 후 남지 않은 영역(나중 도형에 완전히 덮임)의 이름으로 준 열원은 실행할 때 거부합니다.

## 메시와 풀이

기하와 전역·영역별 요소 크기를 전자기 문서처럼 문서의 정확한 값에서 먼저 마이크로미터로
옮깁니다. 도형 수는 그 pm 개수에서, 크기는 그 정확한 값에서 옮깁니다. meshine이 요청한 최소각으로 제약 Delaunay 세분을 한 뒤, 정규화된 좌표를 문서
단위로 되돌리는 과정 없이 SI 미터로 직접 환산해 열 솔버에 넘깁니다. 모든 도형 경계가 요소 변으로 이어지므로 삼각형마다 한 영역에 속합니다.
곡선 경계는 내접 다각형이라 원의 메시 면적은 pi r^2보다 O(h^2)만큼 작습니다. 메시한 문제는
열전도율과 열원을 영역 이름으로 연결해 `galerkin.thermal.solve_steady_heat`에 넘깁니다
([multimaterial](../galerkin/multimaterial.md)).

뒤 도형과 겹치지 않고(원 안에 통째로 들어간 뒤 도형 포함) 다른 경계와 닿지 않는 원은 절점이 정확한
원 위에 있습니다. 그 밖의 원은 다른 도형처럼 다각형으로 메시합니다. 변은
128개이고, 더 작은 크기 h가 걸리면(자신의 크기, 만나는 도형이나 배경의 크기, `mesh.grading`) 변의 길이가 h / 2 이하가 되도록
늘립니다. 메시보다 성긴 다각형에서는 모서리의 열유속이나 응력이 곱게 할수록 커지기 때문입니다. 다각형이므로 이웃 영역과 경계를 하나로
공유합니다.

**두 도형 사이의 아주 가는 틈.** 두 치수를 따로 반올림하면 아무도 그리지 않은 틈이 남습니다. 100 mm 영역에 폭 99.998 mm인 상자를 둔 경우입니다. 메시는
폭만큼 작은 삼각형으로 틈을 따라가며, 그 옆의 삼각형은 `element_size`까지 조금씩 커집니다. 도형과 100 mm 정사각형의 오른쪽 벽 사이에 있는 길이 10 mm 틈입니다(한 컴퓨터의 값이며, 더 느린 것에서는 마지막 열이 57초였습니다).

| 틈의 폭 | 0.1 mm | 0.01 mm | 0.005 mm | 0.002 mm |
| --- | --- | --- | --- | --- |
| 삼각형, `element_size` 10 mm | 884 | 6,251 | 12,191 | 30,472 |
| 시간 | 1초 미만 | 2초 | 6초 | 36초 |

길이가 폭만큼 늘 때마다 틈 안에 약 2개, 메시되는 쪽마다 그 옆에 약 5개가 듭니다. 벽에 붙은 틈은 7개, 두 도형 사이의 틈은 12개입니다. 삼각형 하나에 드는 시간은 문서마다 다릅니다. 두 도형 사이의 100,000개가 벽에 붙은 23,000개와 비슷하게 걸렸습니다.

폭이 부품의 긴 쪽의 3e-4 이하인 틈에 드는 삼각형이 모두 약 1,000개 이상이면, 메시를 만들기 전에 `W-GEOMETRY-GAP`이 두 변과 폭과 삼각형 수를 알립니다. 그보다 적으면 시간이 거의 들지 않으므로 알리지 않습니다. 만나게 하려던
두 변이면 좌표를 같게 적으십시오. 뜻한 틈이면 구성 요소의 `accept`로 인정합니다. 한 도형이 스스로 적은 폭(`w`나 `h`)은 알리지 않습니다. 보지 못하는 것: 기울거나
굽은 변 사이의 틈, 두 도형이 거의 나란할 때 생기는 같은 크기의 단(삼각형이 조금만 늘어남), 3D 구성 요소. 시험: `tests/simcase/test_thin_gaps.py`.

**작은 각도 근처의 메시.** 다른 경계에 닿거나 가로지르는 원, 또는 뾰족한 다각형 꼭짓점은
60도보다 작은 입력각을 만들고, 일반 Ruppert 세분은 이런 곳에서 끝나지 않습니다. meshine은 이런
모서리를 따로 처리하고, 그래도 해결하지 못하는 입력은 오류로 거절하며, 잘라내기가 남길 수 있는
분해능 이하의 변은 제거합니다([meshine 개요](../meshine/overview.md#작은-입력각)).
배포 예제의 히터(r = 2 mm)를 놓았을 때 끝없이 돌던 위치는 이제 모두 메시됩니다. Linux에서 다섯 번
실행한 가장 빠른 값:

| 히터가 가로지르는 곳 | 교차 | 시간 | 삼각형 수 | 최소각 |
| --- | --- | --- | --- | --- |
| 아래 변 | 접촉 | 0.51 s | 3030 | 1.41° |
| | 18° | 0.22 s | 2093 | 18.28° |
| | 20° | 0.19 s | 2062 | 21.09° |
| | 25° | 0.20 s | 2018 | 23.91° |
| | 35° | 0.25 s | 1979 | 28.11° |
| | 45° | 0.13 s | 1716 | 28.45° |
| 강판 윗변(위에서) | 접촉 | 0.78 s | 3942 | 1.41° |
| | 18° | 0.51 s | 2554 | 18.28° |
| | 30° | 0.26 s | 2602 | 28.39° |
| | 45° | 0.18 s | 2116 | 28.52° |

히터는 128각형으로 메시하므로 변과 이루는 모서리 각은 접촉일 때 1.41°이고, 그 밖에는 명목 교차
각도와 최대 1.4° 다릅니다(18°에서 18.28°, 20°에서 21.09°). 그 모서리 각이 28° 하한보다 작으면
모서리 안의 삼각형이 그 각을 그대로 가집니다. 28° 미만 삼각형은 모두 접촉점이나 교차점에서
0.03 mm 이내에 있고, 그 점에서 0.1 mm보다 멀리 뻗는 삼각형은 모두 28.0° 이상입니다. 영역 면적은
잘라낸 기하와 1e-12 mm²까지 같습니다. 예외는 45°로, 잘라내기가 6.3e-7 mm(영역 대각선의 1.4e-8)
길이의 변을 남기고 meshine이 이를 제거해 영역 면적이 3.1e-9 mm² 달라집니다. 전에도 메시되던 30,
41, 50, 60도 교차와 아래 변에서 0.001 mm 떨어뜨린 경우는 절점 하나까지 같은 메시를 만듭니다.
두 변 모두에서 1도부터 89도까지 모든 홀수 각도의 교차가 1.1 s 안에 메시됩니다.

남은 한계: 종료는 이 경우들에서 측정한 것이지 증명한 것이 아니고, Linux에서만 측정했습니다.
meshine이 여전히 처리하지 못하는 입력은 계속 돌지 않고 오류로 끝납니다. 점 상한, 반복 한도, 또는
삼각분할이 구분하지 못하는 경계 점이며, 마지막 경우 오류가 그 점을 알려 줍니다(예: 자신이 속하지
않은 변에서 영역 대각선의 약 1e-9~1e-7만큼 떨어진 꼭짓점. 그 변 위로 옮기거나 충분히 떼어
놓으세요). 도형을 다른 경계에서 떼어 두면 여전히 가장 좋은 삼각형을 얻습니다. 전자기 문서도 같은
메시 생성기를 쓰므로 똑같이 동작합니다.

같은 마이크로미터 숫자로 환산되는 입력은 같은 수치 환경에서 길이 단위 mm, m, um, nm에 관계없이
SI 절점·연결·영역·경계 태그와 정상·과도 해석 필드가 동일합니다. 과도 affine 초기 온도장의 영역
원점도 메시와 같은 정규화→SI 경로를 사용합니다. 재료·하중·온도 값과 해석 시각은 각자의 단위에서
환산하므로 길이 단위에 의존하지 않습니다. 저장 `node_coordinates`는 미터이며 `model.json`은 쓴
문서를 그대로 유지합니다. 길이 단위에 따라 반올림으로 움직일 수 있는 요약 값은 문서 숫자의
삼각분할에서 재는 `minimum_triangle_angle` 하나입니다(아래 회귀에서 1e-12로 비교).

환산 후 한 ulp라도 다른 입력이나 서로 다른 라이브러리 버전·플랫폼 사이의 동일성을 보장하지는
않습니다. 정규화로 기존 um 이외 문서의 이산화가 달라질 수 있으며, 해석해 정확도·수렴 기준은
그대로 적용합니다. meshine 자체가 단위에 무관한 절점 위치를 보장하는 것은 아닙니다.

## 얇은 층에서 생기는 열

두께 h인 층에서 고르게 생기는 열은 그 층을 가로질러 온도를 q h²/(8 k)만큼 휘게 하는데, 선형 요소는 곧습니다. 그래서 요소
하나 두께인 발열층은 층 안의 온도 상승을 잃고, 열을 두 면에 고르지 않게 나눕니다. 1 mm 판 둘 사이에서 1e4 W/m²를 내는
0.05 mm 층(0.01 W/(m K))은 10.4 K 오르는데, 요소 0.5 mm로 풀면 2D는 7.3 K, 3D는 7.8 K였습니다.

**`W-SOURCE-RESOLUTION`** 이 이를 알립니다. 요소의 휨 q h²/(8 k)(h는 요소의 가장 짧은 높이)이 온도 폭의 1.5 %를 넘으면
`physics.<이름>.heat_source_density`(영역에 따로 준 값이면 그 영역 이름까지)에 나옵니다. 휨과, 경고를 없애는 요소 크기와, 영역을 열이 흐르는 쪽으로 가로지르는 데 그 요소가 몇 개 들어가야 하는지를 줍니다. 2D에서는 그 크기를
영역의 `element_size`로 주세요. 3D의 `layers`에서는 그 층을 그 수만큼 같은 재료의 층으로 나누세요. 온도 폭에는 대류·자연 대류·복사의 주위 온도도 넣습니다. 모든 절점의 온도가 같으면(온도가 같은 두 벽 사이에 요소가 하나일 때) 경고가 그렇게 말하고 휨 자체를 기준으로 삼습니다. 결과는 그대로 돌려줍니다. [`thermal.steady3d`](thermal_steady3d.md)와 사각형 문서도 같이
확인하며, 정상 [Joule 문서](electric_joule.md#전류의-열에-견주어-너무-거친-메시)는 따로 정한 규칙으로 확인합니다. 과도·연성 문서는 확인하지 않습니다.

기준은 코드 전에 등록했습니다(2026-12-24). 오차는 요소 안까지 본, 닫힌 해와의 가장 큰 차이를 온도 폭으로 나눈 것입니다. 처음
문턱 3 %는 무작위 적층 78개에서 5 % 넘는 오차 33개 가운데 둘을 놓쳤습니다. 그 뒤에 1.5 %로 낮추고 새 사례로 판정했습니다:

| 기준 | 사례 | 결과 |
|---|---|---|
| 5 % 넘는 오차는 모두 경고 | 새 적층 120개(2D와 3D), 발열 원기둥 32개 | 51개 중 51개, 10개 중 10개: 충족 |
| 오차 1 % 아래에서는 경고 없음 | 같음 | 41개 중 0개, 9개 중 0개: 충족 |
| 권한 크기로 경고가 없어지고 오차가 5 % 아래 | 경고가 난 원기둥 15개와 적층 19개 | 충족, 많아야 1.7 % |
| 오차가 2 %를 넘는 곳에서 휨이 오차의 0.3–1.5배 | 120개 | 0.2–23배: 등록했으나 미충족 |

- 따로 뽑은 표본에서는 놓친 것이 있습니다. 5 % 넘는 오차 약 375개 가운데 20개쯤에 경고가 없었습니다. 모두 11 % 아래이고 대개 요소 안쪽의 오차입니다.
- 3D에서 층 수를 따르면 새 무작위 적층 51개 모두에서 경고가 없어졌습니다(첫 판은 61개 중 22개).
- `physics.<이름>.accept`에 `{"W-SOURCE-RESOLUTION": "<까닭>"}`을 적으면 경고를 확인한 것으로 보고 `run --strict`가 통과합니다. `W-CONDUCTIVITY-RESOLUTION`과,
  과도 문서의 `W-TRANSIENT-OVERSHOOT`·`W-TIME-STEP`도 받습니다.
- 마지막 기준은 **등록했으나 미충족**입니다. 온도 상승을 잃은 층은 휨을 견주는 온도 폭도 줄이므로, 가장 큰 오차에서 어림이 너무
  크게 나옵니다. 휨은 메시가 너무 거칠다는 것을 말할 뿐 온도가 얼마나 틀리는지는 말하지 않습니다.

## 더 잘게 나눈 메시가 움직이는 풀이

열이 잘 안 통하는 얇은 층의 옆면으로 들어온 열유속은 그 층의 두께를 가로질러 빠져야 하고, 옆면 가까이에서 온도가 층을 가로질러
휩니다. 층을 가로지르는 선형 요소 하나는 곧아서 그곳의 최고가 낮게 나옵니다. 0.79와 2.9 W/(m K) 층 사이의 0.076 W/(m K),
2.8 mm 층에 옆면 전체로 794 W/m²가 들어오면 3.24 mm 요소에서 최고가 13 % 낮습니다. 전에는 이런 실행이 경고하지 않았습니다.
열이 물체 안에서 생기지 않고, 고정 온도 옆의 대류도 없기 때문입니다.

**`W-HEAT-RESOLUTION`** 은 풀이 자체를 확인합니다. 선형 정상 풀이 뒤에 메시의 삼각형마다 변의 가운데에서 넷으로 나누고(나눈 결과가
20,000 삼각형 이하이면 두 번, 아니면 한 번), 같은 문제를 다시 풉니다. 두 풀이의 가장 높은 온도와 가장 낮은 온도를 선형 요소에 맞게
키운 것(오차는 크기의 제곱으로 줄어듦)이 양쪽 끝에서 실행의 오차를 온도 폭에 대한 몫으로 어림합니다. 온도 폭은 문서가 주는 가장
낮은 온도(정해진 온도나 주위 온도) 위로의 상승과 가장 높은 온도 아래로의 하강 가운데 큰 것입니다. 데우는 물체와 식히는 물체를
똑같이 봅니다. 2.5 %를 넘으면 `physics.<이름>`에 경고가 나옵니다. 더 잘게 나눈 풀이가 가장 많이 움직인 자리, 그 양, 어림한 오차,
그 자리에 맞는 요소 크기와 그 자리가 든 영역의 이름을 줍니다. 그 크기를 그 영역의 `element_size`로 주세요. 메시 전체를 그 크기로 하면 검사나 실행이 받는 것보다 훨씬 많은 삼각형이 될 수 있습니다. 결과는 그대로 돌려줍니다.

- 같은 문서에 `W-SOURCE-RESOLUTION`, `W-CONVECTION-CORNER`, `W-CONTACT-WITHOUT-AREA` 가운데 하나가 이미 났으면 이 검사는 더 말하지 않습니다.
- 확인하지 않고 `I-HEAT-RESOLUTION-SKIPPED`로 까닭을 말하는 것: 온도에 따라 달라지는 전도도, 복사, 자연 대류, 복사 교환, 운동,
  2차 요소와 곡선 변, 50,000 삼각형이 넘는 메시.
- 영역 문서, 사각형 문서, 축대칭 문서, 2D 사슬의 열 항목을 확인합니다. 과도 문서는 확인하지 않습니다. 3D 정상 문서는 2차 요소에 견주는 따로의 검사가 있습니다([thermal.steady3d](thermal_steady3d.md#메시-검사)).
- `physics.<이름>.accept`: `{"W-HEAT-RESOLUTION": "<까닭>"}`로 경고를 인정합니다.
- 검사는 더 잘게 나눈 메시에서 한두 번 더 풉니다. 작은 메시에서는 실행과 비슷하게, 1초를 넘는 실행에서는 그 절반 안에 걸립니다.
- [시험](../../../../../../tests/simcase/test_heat_resolution.py).

기준은 코드 전에 등록했고(2026-12-31) 새 무작위 문서에서 한 번 판정했습니다. 칩·옆면 열유속·2–4층이 있는 판 1,600건, 그중 처음
400건의 열유속과 원천 부호를 모두 뒤집은 것, 정해진 온도·대류 옆면·칩이 층 경계를 만나는 구석 480건, 축대칭 층 원기둥 46건,
사슬 79건입니다. 오차는 같은 문서를 요소 크기 1/6로(4 %를 넘게 틀리면 1/12로) 푼 것과 견준 가장 높은 또는 가장 낮은 온도의
차를 온도 폭에 대한 몫으로 본 것입니다.

| 기준 | 경우 | 잰 것 |
|---|---|---|
| 5 %를 넘는 오차는 모두 경고 | 5 %를 넘는 판과 구석 82건, 식힌 것 12건, 원기둥 0건 | 82/82(그중 64건은 전에 조용), 12/12: 충족 |
| 오차가 1 % 아래인 곳의 경고는 0.5 % 이하 | 판과 구석 1,737건, 식힌 것 332건, 원기둥 44건 | 0.23 %, 0.30 %, 0: 충족 |
| 권하는 크기로 95 %가 1 % 아래, 나머지는 2.5 % 안이거나 다시 경고 | 경고한 판과 구석 134건 | 96.3 %. 하나가 권하는 크기에서 4.3 % 높고 조용: 등록했으나 미충족 |
| 미터 단위, 부호를 뒤집은 열, 돌리기와 뒤집기에서 같은 말 | 909건, 400쌍, 돌린 것과 뒤집은 것 832건 | 단위와 부호: 충족. 돌린 것 7건과 뒤집은 것 7건의 어림이 10 % 넘게 다름: 등록했으나 미충족 |
| 배열과 요약이 바뀌지 않음 | 2,620건 모두, 내놓은 예제 270개 | 충족. 예제 265개는 같고, 5개는 같은 코드를 두 번 돌려도 달라서 판정 불가 |
| 내놓은 예제, 안내서, Studio 기록에 새 경고 없음 | 예제 270개, 안내서와 Studio 실행의 시험 350개 | 어디에도 새 코드 없음: 충족 |
| 검사 비용은 실행의 절반 이하 또는 1초 이하 | 2,620건 모두 | 3건이 2–4초 실행의 0.52–0.97배: 등록했으나 미충족 |
| 발견 하나에 경고 하나 | 2,620건 모두 | 충족 |
| 기본 시험이 60초 넘게 늘지 않음 | 2D 열을 푸는 시험 파일 122개 | 6,850번 풀이의 검사에 100초, 새 시험 16초: 등록했으나 미충족 |

- 권하는 크기는 제곱 법칙으로 어림한 것입니다. 한 판은 자기 메시에서 2.2 % 낮았고 어림은 7.4 %였는데, 권하는 크기에서 4.3 % 높게
  나오고 경고하지 않았습니다. 그래서 경고는 그 크기에서 다시 돌려 보라고 말합니다.
- 돌리거나 뒤집은 문서는 메시를 새로 만들고, 오차 자체가 메시에 따라 바뀝니다. 832건 중 7건의 어림이 10 % 넘게 움직였고, 가장 큰
  것은 5.8 %에서 7.3 %로였습니다.
- 두 번 나누기는 2,620건 중 셋에서 2–4초 실행의 절반을 넘게 걸립니다.
- 시험이 푸는 2D 열 문서마다 검사가 돕니다. 6,850번 풀이가 합쳐 100초 걸립니다.
  두 번째 나눔을 아끼려고, 한 번 나눈 풀이가 어느 끝도 0.5 %(또는 0.1 %) 넘게 움직이지 않으면 거기서 멈추는 규칙을 등록하고
  3,270건에서 판정했습니다. 경고 9(4)개를 잃고 5 %를 넘는 오차 6(3)개를 놓쳤습니다. 요소 하나로 지나는 얇은 층은 한 번 나누면
  조금, 두 번 나누면 많이 움직이기 때문입니다. 그 규칙은 쓰지 않았습니다.
- 예제 다섯(상변화 둘, 결빙, 압축성 흐름, 균열)은 이 검사 전의 코드에서도 돌릴 때마다 배열이 달라 견줄 수 없었습니다.

## 결과

`result_format`은 `thermal.steady2d-regions-result-v2`, `field_layout`은
`thermal2d-p1-node-cell-regions-v2`입니다(형식 0.2 쌍 `-result-v1`·`-regions-v1`은 은퇴했으며
그 쌍으로 저장한 결과는 이름으로 거부). 저장 필드는 직사각형 경계 배치를 등록부 이름으로 쓴 것
(`node_coordinates`, `triangles`, `temperature`, `heat_flux`, `generated_heat_rate_per_depth`,
`reaction_heat_rate_per_depth`, `residual_heat_rate_per_depth`, `prescribed_node_ids`,
`prescribed_temperature`, `outward_prescribed_heat_rate_per_depth`,
`ambient_convective_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`,
`applied_heat_rate_per_depth`)에 `triangle_regions`(삼각형별 정수 영역 번호, 단위 없음)를 더한
것입니다. 경계 필드는 항상 있습니다(자연 조건이 없으면 0). 각 배열의 단위는 `field_units`에
있습니다. 요약에는 `region_names`(`triangle_regions`의 번호 순서), `regions`(영역별 재료, 삼각형
수, 메시 `area`), `materials` 표, `minimum_thermal_conductivity`, `maximum_thermal_conductivity`,
메시 개수, 달성한 `minimum_triangle_angle`(rad)이 더해집니다. 물리 값은 모두 `{value, unit}`이며
요약은 `resolved_inputs`, `defaults_applied`, `diagnostics`, `extent`, `timing.wall_time`을
유지합니다. 부호와 단위는 경계 계약과 같습니다: 반력은 안쪽으로 들어오는 thermostat 열, 전체
바깥 열(`outward_heat_rate_per_depth`)은 `sum(outward_prescribed + outward_convective - reaction)`,
절점 열량은 모두 깊이당 W/m입니다.

### 복사와 자연대류

정상 영역 문서는 평면이든 [축대칭](#축대칭-문서)이든 변이나 [이름 붙은 경계](#이름-붙은-경계)에
`radiation`(`emissivity`, `ambient_temperature`)과 `natural_convection`(`heat_transfer_coefficient`,
`ambient_temperature`, 기본 `"1 K"`인 `reference_temperature_difference`, 기본 0.25인 `exponent`)을 받습니다.
필드, 식, 단위, 거부는 [직사각형 페이지](thermal_steady_boundary2d.md#복사와-자연대류)와 같습니다. 복사하거나
자연대류하는 모서리는 대류 모서리처럼(양의 방사율이나 계수) 부분의 온도를 붙들므로, 부분에 고정 온도가 없어도
됩니다. 대칭축 `axis` 위의 두 키는 `convection`처럼 거부합니다(`E-CONTRACT`).

비어 있지 않은 키는 `thermal.steady2d-regions-result-v3`와 `thermal2d-p1-node-cell-regions-v3`를 냅니다
(축대칭: `thermal.axisymmetric-regions-result-v3`와 `thermal-axisymmetric-p1-node-cell-regions-v3`). v2에 더해 입력
`radiation`, `natural_convection`(기본값 채움)과 `outward_radiative_heat_rate_per_depth`,
`outward_natural_convective_heat_rate_per_depth`(W/m. 축대칭 경로에서는 `outward_radiative_heat_rate`,
`outward_natural_convective_heat_rate`, 한 바퀴 전체의 W)를 열수지 값과 (N,) NPZ 배열로 담습니다. 열수지는 둘을 셉니다.
키가 없는 문서는 v2 그대로입니다. Studio 열 경로는 키가 있는 평면 영역 문서를 실행하고 결과를 payload 형식
`studio-thermal-steady-regions-v3`로 보내며, 비어 있지 않은 키의 열률 배열을 담습니다. 페이지는 각 배열을 경계
절점에 그립니다([Studio의 정상 열](thermal_studio.md)). 축대칭 영역 문서는 Studio가 계속 거부합니다. 빈 객체는
키가 없는 것과 같습니다.
`export_fields`는 배치를 이름을 밝혀 거부합니다: `layout '<layout>' holds radiation and natural convection heat
rates; its VTU export is not supported yet: read them from fields.npz`.

평면 정상 영역 문서는 `enclosure_radiation`도 받습니다. 나열한 경계(빈 공간 피처의 경계 등)가 galerkin의 시야
인자로 서로, 그리고 주변과 복사를 주고받습니다. [면 사이 복사 교환](thermal_enclosure_radiation.md)을 보세요.

### 고정 온도 옆의 대류

온도 T₀로 고정한 경계가 대류 경계와 만나는 곳에서는 온도가 거리의 p제곱으로 T₀에서 멀어지고, 모서리에서 k/h_c 안쪽에서만 대류가
열유속을 제한합니다(h_c는 `heat_transfer_coefficient`, k는 열전도율). 한 재료가 각 α로 모서리에 닿으면 p = 90°/α입니다. 직각에서 1,
평평한 면(가열 패드 옆의 냉각 면)에서 1/2, 270°의 오목한 모서리에서 1/3입니다. 요소가 어느 쪽에든 거칠면 열이 너무 많이 지나갑니다.
40 mm × 20 mm 단열재(0.04 W/(m K))의 한 변에 200 W/(m² K)를 주고 2 mm 요소로 풀면 약 35 % 더 나갑니다. 요소를 줄이면 답은
수렴하지만, p가 작을수록 느립니다.

**`W-CONVECTION-CORNER`** 는 어림한 초과열이 대류 열량의 5 %를 넘으면
`physics.<이름>.convection.<경계>.heat_transfer_coefficient`에서 이를 알립니다. 어림값과, 그것을 5 % 아래로 내리는 모서리의 요소 길이를
적습니다. p가 아주 작아 그 길이가 지금의 천분의 일보다 짧아야 하면, 요소를 줄여도 소용없다고 적습니다. 결과는 그대로 돌려줍니다.
`run --strict`는 이 경고에서 멈춥니다. 받아들이려면 계수를
`{"value": "200 W/(m^2 K)", "accept": {"W-CONVECTION-CORNER": "<까닭>"}}`로 적습니다.

어림은 푼 온도를 읽습니다. 열량이 틀어지는 양은 온도의 오차와 w의 오차가 함께 만드는 에너지입니다. w는 다른 열이 없을 때
T₀ − T_amb가 각 점에 닿는 몫입니다. 열원이나 열유속이 없으면 둘은 하나이고, 그 양은 1 m당 `A / |T₀ − T_amb|`,
`A = c E + b h_c e (T₀ − T)²`입니다. E는 모서리를 둘러싼 요소들의 k |∇T|²의 합, e는 대류 쪽 첫 요소 변의 길이, T는 그 변의 먼 끝의
온도입니다. 열원이나 열유속은 A를 키우는데, 대부분은 요소가 정확히 담는 매끈한 온도입니다. 그래서 A를 w만의 값
`k (T₀ − T_amb)² G(h_c e/k)`와 견줍니다. G는 k/h_c보다 훨씬 큰 쐐기에서 잰 양이며(`simcase/convection_corner.py`의 표 `LARGEST`), 대류
면이 k/(2 h_c)보다 짧으면 줄입니다. A가 더 크면 p가 2/3 이하에서는 둘의 기하 평균을, p = 1부터는 작은 쪽을 어림으로 씁니다. 열원은
방향을 뒤집기도 하며, 그때 경고는 «too little»이라고 적습니다. p는 모서리를 둘러싼 요소들의 각과 열전도율에서 구하므로 재료가 만나는
모서리도 다룹니다. 방향별 열전도율은 모서리에 수직인 평면의 두 주값의 기하 평균으로 세고, 각은 그것이 방향에 따라 달라지지 않는
좌표에서 잽니다. c, b, G는 p와 요소 차수에 따라 다릅니다:

| 한 재료의 모서리 각 | 45° | 60° | 90° | 135° | 180° | 270° |
|---|---|---|---|---|---|---|
| p | 2 | 1.5 | 1 | 0.67 | 0.5 | 0.33 |
| 1차 요소의 c, b | 0.074, 0.132 | 0.065, 0.146 | 0.216, 0.164 | 0.401, 0.182 | 0.544, 0.190 | 0.843, 0.196 |
| 2차 요소의 c, b | 0, 0.045 | 0, 0.050 | 0, 0.069 | 0.024, 0.099 | 0.116, 0.113 | 0.246, 0.132 |

값은 1/p로 보간합니다. p가 1/3보다 작으면 c와 b는 마지막 둘을 잇는 직선을 p = 0.1까지, G는 요소 길이의 2p제곱을 따릅니다. 3D에서는
함께 갖는 모서리를 따라 같은 어림을 씁니다. 3D는 [`thermal.steady3d`](thermal_steady3d.md),
[`thermal.transient3d`](thermal_transient3d.md), [`joule.steady3d`](joule_steady3d.md), [`joule.transient3d`](joule_transient3d.md),
[`thermoelectric.*`](thermoelectric3d.md)가, 2D는 마지막 시각을 읽는 [`thermal.transient2d`](thermal_transient2d.md)와
`joule.steady2d`, `joule.temperature2d`도 검사합니다. 열탄성 종류, 열 초기 응력이 있는 `mechanics.buckling3d`와
`mechanics.prestressed_modes3d`, [`em.induction_heating3d`](em_induction_heating3d.md)의 열 단계도 똑같이 검사합니다. 기본값이 2차인
[`thermal.conjugate2d`, `thermal.conjugate3d`](conjugate_heat.md), [`thermal.buoyant2d`](buoyant_flow.md), 그리고 3D 역학 종류의
`element_order` 2는 2차 요소의 값을 씁니다.

앞의 두 꼴은 검토 뒤에 거두었습니다. 직각 하나에만 맞춘 첫 꼴(2026-12-23)은 150° 이상의 각에서 오차 10~24 %에, 재료가 만나는
모서리에서 39 %에 경고하지 않았습니다. 다음 꼴은 열원이 만드는 매끈한 온도까지 오차로 세어, 0.14 % 안에서 맞는 결과에 8~4700 %를
경고했습니다. 아래 기준은 지금 꼴을 재기 전인 2026-12-24에 등록했습니다. c, b, G는 열원 없는 한 재료 쐐기로만 맞췄고, h_c e/k는 c와 b가
20까지, G가 130까지입니다. 처음 재고 나서 바꾼 것은 **사후**입니다: 물체를 작다고 보는 길이(열원이 있는 문서 234개로 정함)와 p = 1/3
아래에서 G의 기울기입니다. 둘 다 그 뒤에 처음 보는 사례로 판정했습니다. 오차는 모서리로 갈수록 고운 메시나 훨씬 고운 메시의 대류
열량과 비교한 값입니다:

| 기준 | 사례 | 측정 |
|---|---|---|
| 오차가 7 %를 넘으면 모두 경고 | 20°~330°의 쐐기 2,030개(재료 하나 또는 열전도율 비 0.01~100인 둘, 1차와 2차), 두께 0.5~3 mm의 냉각 핀 416개 | 충족: 7 % 초과 1,082개와 105개 |
| 위와 같음 | 열원이나 열유속이 있고 T₀가 T_amb와 1~10 K 차이인 무작위 판·패드·기운 옆면·오목한 모서리 393개 | 138개 중 137개 경고. 7.1 %의 하나는 경고 없음: **등록했으나 미충족** |
| 오차가 3 % 아래이면 경고 없음 | 쐐기와 핀 | 쐐기 하나가 2.0 %에서 경고: **등록했으나 미충족** |
| 위와 같음 | 열원이나 열유속이 있는 393개 | 211개 중 7개 경고: **등록했으나 미충족** |
| 오차가 7 %를 넘는 곳에서 어림이 실제의 0.6~1.6배 | 쐐기 | 1,082개 중 1,050개가 0.75~1.6배, 나머지는 2.1배까지: **등록했으나 미충족** |
| 위와 같음 | 핀 | 0.52~1.51배, h_c e/k ≥ 45인 셋이 0.6 아래: **등록했으나 미충족** |
| 위와 같음 | 열원이나 열유속이 있는 393개 | 138개 중 103개, 전체로 0.53~3.1배: **등록했으나 미충족** |
| 권하는 길이로 다시 풀면 경고가 없고 오차가 7 % 아래 | 쐐기, 다시 푼 617개 | 7 %를 넘는 오차 없음, 넷은 한 번 더 경고: **등록했으나 미충족** |
| 위와 같음 | 열원이나 열유속이 있는 393개, 다시 푼 169개 | 7 %를 넘는 오차 둘(7.4와 12.3 %), 다섯은 한 번 더 경고: **등록했으나 미충족** |
| 경고가 뜨는 배포 예제가 없고 결과가 바뀌지 않음 | 배포 예제 | 충족 |

같은 방법으로 잰 문서: 평면과 축대칭의 평평한 면 위 패드, `thermal.conjugate2d`에서 흐름 아래의 단열 고체와 벽, `thermal.buoyant2d`,
`thermal.conjugate3d`는 7 %를 넘는 오차에 모두 경고하며, 그곳의 어림은 실제의 0.6~1.3배입니다.

**어림이 벗어나는 까닭**(2026-12-24, 기준을 판정한 뒤 새 문제로 잼. 쐐기, 핀, 열원이 있는 모서리를 모서리로 촘촘해지는 메시와 견줌).

- **요소의 배치.** c와 b는 p와 요소의 차수만 알고 요소의 모양은 모릅니다. 같은 모서리와 같은 h_c e/k에서도 요소 둘에서 여섯으로 나누는
  방법에 따라 어림이 1.4배까지 달라집니다. h_c e/k = 0.3인 평평한 면에서는 실제의 0.65배에서 0.93배까지입니다. 어림이 실제의 0.7배보다
  작으면 오차가 7 %여도 경고하지 않습니다.
- **재료 둘.** c와 b는 재료 하나인 쐐기에 맞췄는데, 재료가 만나는 모서리는 p가 같아도 다르게 나뉩니다. 고정한 쪽의 열전도율이 45배인
  261° 모서리에서는 어림이 실제의 2.04배이고, p가 같은 재료 하나인 모서리에서는 1.00배입니다.
  재료 둘인 무작위 모서리 345개 가운데 둘이 오차 3 % 아래에서 경고했고, 재료 하나인 117개에서는 없었습니다.
- **h_c e/k가 큰 2차 요소.** b는 20까지 맞췄는데, 변화를 h_c e로 나눈 값은 그 뒤에도 커집니다. 직각인 핀에서 10일 때 0.066, 45일 때
  0.092, 100일 때 0.102이고 b는 0.069입니다. 그래서 어림은 45에서 실제의 0.57배, 100에서 0.49배로 떨어집니다. 1차 요소는
  20~200에서 0.94~1.04배입니다.
- **열원이나 열유속.** 변화는 두 오차가 나누는 에너지인데, 기하 평균은 두 오차의 모양이 같을 때만 그 값입니다. 모양이 다르면 어림은 두 오차
  사이 코사인의 역수만큼 커집니다. 평평한 면과 270° 모서리에서 h_c e/k가 1을 넘을 때 가장 뚜렷하며, 코사인이 0.27인 곳에서 어림이
  실제의 8.6배였습니다.
- **권하는 길이**는 지금 메시에서의 비가 그대로라고 보고 4 %를 겨눕니다. 새 메시에서 그 비가 지금의 1.25배보다 커지면 다시 경고합니다.

**한계: 발열이 있고 냉각이 센 패드.** 평평한 면(T₀로 고정한 패드 옆의 냉각 면)에 발열이 크고 T₀가 T_amb에 가까우며 h_c e/k가 1을 넘으면 헛경고가 잦습니다.
독립 검토에서 h_c e/k가 1보다 작은 35건에는 없었고, 1~5에서 26건 중 8건, 5를 넘으면 31건 중 21건이었습니다. 1을 넘는 57건 중 29건입니다. 어림은 5~31 %인데 실제는
0.3~2.9 %였고, 요소를 줄여도 비는 그대로 컸습니다. 위 표의 «211개 중 7개»는 이 조건을 따로 담지 않은 표본입니다. 7 %를 넘는 오차를 놓친 것은 없습니다. 요소를 더 줄이기 전에
절반 길이의 요소로 푼 열량과 견주십시오.

막대의 깊이 방향에 요소가 하나나 둘인 거친 3D 메시에서는 두 기준이 **등록했으나 미충족**입니다. 네 경우(오차 8.7~56 %)에서 어림이
실제의 0.54~0.58배이고, 그 가운데 `thermal.transient3d`는 오차 8.7 %(어림 4.4 %)에서 경고하지 않았습니다. 더 고운 3D 메시에서는
0.7~1.2배입니다. 주위 온도가 다른 두 대류 면이 만나는 곳에서도 같은 종류의 오차가 생기지만 세지 않습니다.

평평한 대류 면 위의 고정 온도 옆에서는, 물체에 고른 발열이 있고 T₀가 T_amb와 10 K 안에서 차이 나며 h_c e/k가 1을 넘으면 경고가 지나칩니다.
따로 만든 그런 패드에서 오차가 3 % 아래인 92개 중 29개에 경고가 떴고(h_c e/k가 1 아래인 35개에서는 없음), 실제가 0.3~2.9 %인데 어림은 5~31 %였습니다.
열전도율 텐서가 옆면에 대해 돌아간 3D 패드에서는 오차 13.8 %에 경고가 없었습니다(어림 3.2 %).

## 이름 붙은 경계

[버전 1 형상 블록](geometry_document.md)을 가진 문서는 `prescribed_temperature`·`inward_heat_flux`·`convection`
항목(과도 러너는 `prescribed_temperature`)을 도메인 네 변 밖의 경계에도 줄 수 있습니다.

- [2단계 엔진](geometry_engine.md)이 선언하는 외부 태그: `boundary_tags` 이름, 빈 공간 피처(`material: null`)나
  sliver 틈의 경계에 붙는 `outer`.
- 구성 요소의 경계 선택(`selections`). 메시는 선택 이름으로 절점을 이름 짓고(`mesh.boundary[이름]`), 선택의 곡선이
  모두 외부(도메인이나 빈 공간)에 놓이면 같은 변이 가진 변 태그나 `outer` 태그 옆에 변 태그도 붙입니다
  (`mesh.boundary_edges[이름]`). `prescribed_temperature`는 어떤 선택이든, 두 영역 사이 경계면도 이름 지을 수
  있습니다(내부 표면의 처방 온도; galerkin이 내부 절점을 고정, 2026-11-08). flux·convection은 외부 변이 필요하므로
  경계면 선택은 이름 밝혀 거부합니다.

빈 공간 피처는 구멍입니다. 메시하지 않으며 그 경계는 외부 경계이고 **이름을 짓지 않으면 단열**입니다(HQ 결정
2026-11-08). 빈 공간만 접하는 변은 메시 변이 없어 데이터를 주면 이름 밝혀 거부됩니다. 메시 변 하나는 flux 항목 하나·
convection 항목 하나를 받습니다. 같은 변에 변 태그와 선택이 둘 다 데이터를 주면 거부합니다. 온도 고정도 양의 계수인
대류도 없는 연결 부분(빈 고리 속 섬 등)은 실행할 때 그 영역 이름으로 거부합니다. 빈 공간 경계 `outer`에 대류를 주면
붙잡힙니다. 모든 경계 선택의 변은
(내부 것도) galerkin 메시의 `mesh.selection_edges`에 있습니다(계약 `provenance_edges`의 선택 읽기). 아직 다른 곳은
읽지 않습니다.

검사 G5-1~G5-5(`tests/simcase/test_thermal_named_boundaries.py`, 2026-11-08 HQ 작업 기록에 사전 등록, 같은 날 Linux·
Python 3.12 고정 환경에서 측정): 빈 판 속 빈 구멍이 있는 강철 원판에 `boundary_tags`와 선택으로 두 원에 Dirichlet을
주면 중간 반지름에서 대수 분포와 온도 차의 1e-3 이내; 구멍 벽의 flux는 정확히 `g`×벽 다각형 길이, convection은 직렬
저항 열량과 2e-3 이내, 둘 다 열 균형 1e-10 이내; 이름 없는 구멍은 단열(균형 1e-10); 거부(경계면 선택·모르는 이름·영역
선택·겹친 변); 과도 러너의 선택 Dirichlet과 거부; 버전 1 블록이 없는 문서는 네 변만.

## 축대칭 문서

[버전 1 형상 블록](geometry_document.md)에 `axisymmetric` 구성 요소가 있는 `thermal.steady2d`·`thermal.transient2d` 영역
문서는 회전체입니다.
구성 요소의 (x, y)는 (r, z), `domain.xmin`은 안쪽 반지름(속이 찬 물체는 `0`)이고 피처·재료·열원은 같은 방식으로
적용됩니다. 메시는 [2단계 엔진](geometry_engine.md)이 (r, z)로 만들고, galerkin의
[축대칭 측도](../galerkin/thermal_axisymmetric.md)(`coordinate_system="axisymmetric"`, 부피 측도 `2πr dr dz`; 과도 러너는
[축대칭 과도 열](../galerkin/transient_heat.md#축대칭-과도-열))로 풉니다.

- **변.** `xmin == 0`이면 r = 0 변은 메시 태그 `axis`이며 대칭축입니다. 자연 정칙성을 가지므로
  `prescribed_temperature`·`inward_heat_flux`·`convection` 항목을 받지 않습니다(이름 밝혀 거부; 그런 도메인에 없는
  `left`도 거부). 물리적 변은 `right`(바깥 반지름)·`bottom`·`top`입니다. 환형(`xmin > 0`)은 `left`를 안쪽 반지름으로
  유지합니다.
- **결과.** 실행은 `AxisymmetricRegionThermalRunResult`를 돌려주며 식별자는 `thermal.axisymmetric-regions-result-v2`와
  `thermal-axisymmetric-p1-node-cell-regions-v2`입니다. 절점 열량은 **전체 회전의 전력 W**이고 필드 이름은 `_per_depth`
  없는 등록부 이름 `generated_heat_rate`·`reaction_heat_rate`·`residual_heat_rate`·`outward_prescribed_heat_rate`·
  `ambient_convective_heat_rate`·`outward_convective_heat_rate`·`applied_heat_rate`입니다. 요약의 합계도 같은 이름이고
  (`generated_heat_rate`·`outward_heat_rate` 등) `coordinate_system: "axisymmetric"`을 기록합니다. 온도(K)·열유속(W/m²)·
  삼각형 영역은 Cartesian 실행과 같고, 영역 넓이는 `meridional_area`(자오면 단면)입니다. Cartesian 식별자와 `_per_depth`
  이름은 이런 결과에 쓰지 않으며 `geometry.depth`는 거부합니다(회전체에는 깊이가 없음).
- **과도 결과.** `thermal.transient2d` 문서는 `AxisymmetricTransientRegionRunResult`를 돌려주며 식별자는
  `thermal.axisymmetric-transient-regions-result-v2`와 `thermal-axisymmetric-transient-p1-node-cell-regions-v2`입니다.
  [과도 영역 결과](#과도-문서)의 이력에서 절점 열량은 W의 `generated_heat_rate`·`reaction_heat_rate`·`residual_heat_rate`·
  `heat_storage_rate`, 저장 열은 J의 `stored_heat`, 이차 functional은 J K의 `thermal_energy_functional`입니다. 요약의
  합계도 같은 이름이고(`generated_heat_rate`·`heat_storage_rate`·`outward_heat_rate`·`heat_rate_imbalance`·`stored_heat`·
  `thermal_energy_functional`) `coordinate_system: "axisymmetric"`을 기록합니다. 온도 고정 이름은 정상과 같고(`axis`와
  r = 0의 `left`는 이름 밝혀 거부), 초기장·표본 이력·열원 map은 Cartesian 과도 규칙 그대로입니다.
- **받지 않는 곳.** 도파관 러너(회전체는 그 물리가 아님; `xmin`과 무관하게 검증에서 거부)와 Studio(정상·과도 모두 축대칭
  payload 없음)는 축대칭 구성 요소를 이름 밝혀 거부합니다. `export_fields`·`export_time_series`는 저장한 결과를 (r, z)
  점의 VTU·PVD로 씁니다.

검사 G4-1~G4-5(`tests/simcase/test_thermal_axisymmetric_regions.py`, 2026-11-07 HQ 작업 기록에 사전 등록, 같은 날 Linux·
Python 3.12 고정 환경에서 측정): 균일 가열 속찬 원통(반지름 3 mm, 메시 0.1 mm)이 모든 절점에서 정확한 포물선
`Q (R² − r²) / (4k)`와 축 상승의 2e-3 이내로 일치하고 `Q π R² L`을 1e-9 이내로 흡수하며 열 균형 결함 1e-10 이내; 전도 껍질
속 가열 코어가 해석적 축·경계면 상승과 2e-3 이내; 열원 없는 환형이 중간 반지름에서 온도 차의 1e-3 이내로 대수 전도;
축·left 거부, 다른 러너·Studio 거부, 결과 식별자·필드 이름.

검사 G7-5(같은 파일, 2026-11-08 사전 등록·같은 날 측정): 과도 원통 문서가 과도 축대칭 식별자와 `_per_depth` 없는 이름만으로
돌아오고 저장·내보내기(시각 index의 VTU와 PVD 시계열)되며, 열원 전력은 `Q π R² L`의 1e-12, t0의 열량은 `c T0 π R² L`의
1e-12, 단계별 열수지 결함은 열량의 1e-10 이내; 기하급수로 커지는 단계로 같은 메시의 정상 축대칭 문서 온도에 상승의 1e-6
이내(reaction 1e-6)로 도달; 축·left 거부와 과도 문서의 Studio 거부. 엔진 수준 검사 G7-1~G7-4(Bessel 급수 냉각 수렴·
열수지·정확한 열량·정상 극한·Cartesian 기본값)는 [galerkin 페이지](../galerkin/transient_heat.md#축대칭-과도-열)에 있습니다.

## 검증

`tests/simcase/test_thermal_regions.py`, 비교 전에 고정한 기준:

| 검사 | 기준 |
| --- | --- |
| 층상 벽 문서(10 mm 강철 Q = 2e5 W/m^3, 20 mm 단열재, 400/300 K) 대 `refsol.thermal_multilayer.layered_slab`, 메시 크기 2, 1, 0.5, 0.25 mm | 마지막 두 구간에서 T L2 차수 >= 1.8, 열유속 L2 차수 >= 0.9; 열수지 <= 1e-10 |
| 같은 벽을 mm, m, um, nm으로 | SI 절점·삼각형·T·열유속 동일; 기존 해석해 절대 오차 기준 유지 |
| 배포 예제 대 같은 메시의 `solve_steady_heat` 직접 호출 | 온도·반력 동일; 열원 = Q x 메시 히터 면적(1e-12); 히터 면적이 pi r^2의 1% 이내; 바깥 열 = 열원(1e-10) |
| 저장 필드와 요약 | 형식, `triangle_regions`, 경계 필드, 영역 표, 재료, 전체 면적, 모델 사본 |
| CLI | validate·run 종료 코드 0, 기존 출력이면 1 |
| 잘못된 문서 19개, 덮인 열원 영역, 영역 밖 도형, sliver 한계보다 작은 도형 | `DocumentError`로 거부 |
| 나중 도형에 덮인 도형 | 삼각형 없음, 실행 기록에 이름 |
| 강판 윗변을 가로지르게 옮긴 히터 | 다각형으로 메시(하위 프로세스, 300 s 제한), 열수지 <= 1e-10 |
| 아래 변이나 강판 윗변에 접하거나, 아래 변을 18, 35, 45도로 또는 윗변을 18, 45도로 가로지르는 히터(전에 끝나지 않던 7가지 위치) | 하위 프로세스(120 s 제한)에서 10 s 안에 메시; 태그는 정확히 네 변; 영역 면적이 `resolve_regions`와 1e-9 mm^2(45도는 1e-8)까지 일치; 최소각 >= 입력 모서리 각과 28도 중 작은 값 - 1e-6 |
| 정확한 원 규칙 | 다른 모든 경계와 떨어지고 안에 뒤 도형이 없는 원만 정확한 원으로 메시 |
| 잘랐을 때 다각형과 선 조각이 되는 오목 도형 | 다각형 부분만 메시, 열수지 <= 1e-10, 전자기 문서의 정확한 원 유지 |
| 사각형 문서 | 비어 있지 않은 `materials`는 여전히 거부, 원래 결과 형식 |
| Studio 검증 | 예제가 Studio 열 route에서 메시·작업자 호출 없이 `ok: true`로 검증됨 |

처음 실행했을 때 관측값(메시 크기 2 → 0.25 mm):

| 양 | 값 | 차수 |
| --- | --- | --- |
| T L2 (K m) | 4.07e-6, 1.03e-6, 2.59e-7, 6.42e-8 | 1.98, 2.00, 2.01 |
| 열유속 L2 (W/m) | 0.478, 0.241, 0.121, 0.0603 | 0.99, 1.00, 1.01 |

복합 원통과 경계면 열유량을 포함한 엔진 수준 영역별 검증은
[multimaterial](../galerkin/multimaterial.md)에 있습니다.

## 과도 문서

`background`/`shapes`가 있는 `thermal.transient2d` 문서는 정상 영역 문서와 같은 기하,
`materials` 표, `mesh`(`element_size`, `minimum_angle`)를 쓰고, 시간 규칙은
[thermal_transient2d](thermal_transient2d.md)와 같습니다: 증가하는 명시적 시각의
`study: {"type": "transient", "time": {"unit": "s", "values": [...]}}`, `initial_temperature`
(`"300 K"` 같은 균일 값 또는 `affine` 객체), 변별 `prescribed_temperature`(값 하나 또는 요청
시각마다 표본을 둔 tagged array, t0에서 초기장과 일치). 사용하는 모든 재료에
`thermal_conductivity`(값 하나 또는 [온도 표](thermal_conductivity_table.md))와 `volumetric_heat_capacity`가 필요하고, `heat_source_density`는 값 하나
또는 `{영역 이름: 값}`입니다. physics 수준의 `thermal_conductivity`나 `volumetric_heat_capacity`는
거부합니다. 배포 예제는 `transient_thermal_regions`
(`examples/simcase/transient_thermal_regions.json`)입니다.

결과는 `thermal.transient2d-regions-result-v2`, `thermal2d-transient-p1-node-cell-regions-v2`
(`-v1` 쌍은 은퇴)로 사각형 과도 필드를 등록부 이름(`time`, `temperature`, `heat_flux`,
`generated_heat_rate_per_depth`, `reaction_heat_rate_per_depth`, `residual_heat_rate_per_depth`,
`heat_storage_rate_per_depth`, `stored_heat_per_depth`, `thermal_energy_functional_per_depth` 등)으로
쓰고 정적 `triangle_regions`를 더합니다. 요약에는 `region_names`, `regions`, `materials`, 메시 개수가
더해집니다. `stored_heat_per_depth`는 영역별 열용량을 쓴 `1^T M T`입니다. 전체 이력을 메모리에
둡니다(O(단계 수 x (절점 + 삼각형))). 아래 수렴 연구의 최대 메모리는 약 825 MiB였습니다.

검증(`tests/simcase/test_transient_thermal_regions.py`):

| 검사 | 기준 |
| --- | --- |
| 모든 영역에서 Q_i = r c_i, 단열 변 | 모든 절점·시각에서 T = T0 + r t(300 K의 1e-10), 열유속 1e-9 W/m^2 미만 |
| 긴 시간 극한(500 s 간격, 1e4 s까지) 대 정상 영역 문서 | 같은 메시, 마지막 온도가 온도 상승의 1e-9 이내 |
| 같은 메시의 `solve_transient_heat` 직접 호출 | 온도·열유속·반력·열량 동일 |
| 균일 300 K에서 가열하는 층상 벽(Q 2e5 / 5e4 W/m^3, 양끝 300 K) 대 `refsol.transient_heat_multilayer.LayeredWall.source_driven`, 메시 크기 4, 2, 1, 0.5 mm, dt = 1/64 s, 20 s 관측 | 마지막 두 구간에서 T L2 차수 >= 1.8, 열유속 L2 차수 >= 0.9; 0.5 mm에서 dt를 절반으로 하면 각 오차 변화 <= 5% |
| 한 재료만 쓴 문서 대 사각형 과도 문서 | 열원 1e-12 일치, 최고 온도 2e-3 K 이내 |
| 저장 필드, CLI, 잘못된 문서 11개(하나는 영역 밖 도형), Studio 검증 | 형식·영역·재료, 종료 코드, `DocumentError`, 작업자·메시 호출 없이 Studio 검증 |

수렴 기준의 앞선 두 구성은 후진 Euler의 1차 시간 오차가 공간 오차와 분리되지 않아 실패했습니다.

| 구성 | 관측 | 결과 |
| --- | --- | --- |
| dt = 1/4 s, 180 s까지 | 20, 60, 180 s | 마지막 구간 T 차수 0.62, 0.52, 0.88; dt/2에서 T 오차 43%, 44%, 37% 변화(열유속 차수 0.99-1.00은 통과) |
| dt = 1/64 s, 20 s까지 | 5, 10, 20 s | 마지막 구간 T 차수 1.72, 1.86, 1.92; dt/2에서 T 오차 13%, 7.1%, 4.4% 변화 |

남긴 기준은 두 번째 실행에서 분리 기준을 만족한 유일한 시각인 20 s를 관측하며, 이 시각은 실행을
본 뒤 골랐습니다. 관측값(메시 크기 4 → 0.5 mm): T L2 1.81e-4, 4.75e-5, 1.18e-5, 3.11e-6 K m
(차수 1.93, 2.01, 1.92), 열유속 L2 0.942, 0.477, 0.241, 0.121 W/m(차수 0.98, 0.99, 1.00),
dt/2 변화 4.4%(T)와 3e-8(열유속). 이 해상도에서 더 이른 과도 시각은 위의 정확 재현·엔진 일치
검사와 [multimaterial](../galerkin/multimaterial.md)의
엔진 검증으로만 다룹니다.

## 호출자를 위한 메시 상한

서버처럼 직접 쓰지 않은 문서를 실행하는 호출자는 영역 실행이 메시하는 크기를 풀이 전에 제한할 수
있습니다. `simcase.run`은 선택적인 키워드 전용 상한 세 개를 받습니다.

```python
from simcase import MeshLimitError, check_mesh_limits, run

try:
    result = run(doc, max_input_vertices=2048, max_nodes=10201, max_triangles=20000)
except MeshLimitError as exc:
    print(exc.quantity, exc.count, exc.limit)     # for example: input_vertices 2054 2048
```

- `max_input_vertices`는 기하가 meshine에 넘기는 루프 꼭짓점 수(아래)를 제한합니다. 영역을 조립하는
  동안, meshine이 영역을 만들기 전에 검사합니다.
- `max_nodes`는 meshine에 `max_points`로 넘기므로, 이를 넘는 첫 삽입에서 메시가 멈춥니다(meshine의
  `MeshSizeLimitError`). 메시 후에 정확한 절점 수를 한 번 더 비교합니다.
- `max_triangles`는 메시 후 정확한 삼각형 수와 비교합니다.

모든 검사는 풀이 전에 실행됩니다. 각 상한은 양의 `int` 또는 `None`이며 `None`은 검사하지 않습니다.
상한이 없으면 실행은 상한 없는 실행과 정확히 같고, `max_nodes`를 주지 않으면 meshine은 자체 기본
상한인 300,000점을 유지합니다. 상한은 영역 문서에만 적용됩니다: 정상·과도 열전도,
[영역 전기 전도와 정상 줄 가열](electric_joule.md#재료-영역-전기-정상-전도), [영역 기계](mechanics2d.md#재료-영역과-이름-있는-경계).
사각형 열전도·전기·줄 가열·기계 문서, `joule.temperature2d` 문서, 전자기·공진기 문서에 상한을 주면
`ValueError`이고, `bool`, 부동소수점 수, 1보다 작은 값도 마찬가지입니다. 두 열전도 종류, 전기·줄 가열
종류, 기계 종류는 어떤 문서가 상한을 받는지 물리 등록표(`PhysicsKind.accepts_mesh_limits`)에 선언하고,
`run`은 이를 통해 그 실행기에 상한을 넘깁니다. 다른 종류의 실행기는 바뀌지 않습니다.
`max_nodes`에는 `MeshSizeLimitError`가 있는 meshine이 필요합니다. 더 오래된 meshine이 설치되어 있으면 이
상한을 준 실행은 `ImportError`를 발생시키고, 다른 실행은 그대로입니다.

메시 전 작업을 제한하는 것은 `max_input_vertices`뿐입니다. `max_nodes`와 `max_triangles`는 meshine이
영역을 만든 뒤에 작동하는데, 영역 만들기는 모든 루프 변을 모든 꼭짓점과 비교하므로 O(E·V)이고,
고립된 원은 그보다 먼저 꼭짓점을 만들거나 0에 가까운 `mesh.element_size`에서는 만드는 중에 실패합니다.
`max_input_vertices` 없이 영역 크기를 2 mm로 두고 전역 `mesh.element_size`를 0.004 mm로 한 정상 예제는 `max_nodes`
10,201이 수십 초 뒤에야 거절하고(Linux에서 두 번 측정해 28 s와 45 s), 5e-324에서는 상한이 없을 때처럼
`OverflowError`로 끝납니다. 다른 사람이 쓴 문서에는 `max_input_vertices`도 주세요.

**루프 꼭짓점.** 루프 꼭짓점은 도형의 불리언 연산 후 meshine의 `Domain.add_region`에 넘기는 루프의
항목 하나이며, 바깥 경계와 구멍을 똑같이 셉니다.

- 배경 안의 도형은 자기 경계로 한 번, 배경의 구멍으로 한 번, 두 번 셉니다.
- 나중 도형이 앞 도형을 여러 조각으로 자를 수 있고, 조각마다 루프가 따로 있습니다. 각각 255점인 두
  빗 모양 다각형이 서로 가로지르면 32,776입니다.
- 다른 경계가 닿거나 가로지르는 원, 또는 나중 도형과 겹치는 원은 128각형이거나, 걸리는 가장 작은 크기 h에서
  사분원마다 변 ceil(πr / h)개가 더 많으면 그만큼입니다.
- 정확한 meshine `Circle`로 메시하는 고립된 원은 자기 `element_size`가 있어도 **전역**
  `mesh.element_size`로 max(16, int(4πr / `mesh.element_size`))개를 세고, 둘러싼 영역의 구멍으로 한 번 더
  셉니다. 배포된 정상 예제는 `mesh.element_size` 0.0246 mm에서 루프 꼭짓점이 2054개이고, 그중 2042개가
  히터입니다.

이 수는 meshine 자체의 T자 접합 분할 전에 세므로, meshine이 처리하는 루프는 더 길 수 있습니다.
이 수는 실제로 메시하는 것, 곧 문서의 마이크로미터 사본(메시와 풀이 참고)의 수입니다. 도형의 불리언
연산과 원 규칙은 단위에 의존하지 않으므로 보통 문서 자체의 숫자로 센 수와 같고, 시험이 쓰는 밀리미터
문서 22개에서도 같습니다. 4πr / `mesh.element_size`가 정수에서 반올림 오차 이내에 있으면 다를 수 있습니다.
영역 크기를 2 mm로 둔 정상 예제는 `mesh.element_size` 4π·2/20 mm에서 밀리미터로는 루프 꼭짓점이 52개,
메시하는 마이크로미터 사본에서는 50개이며, 세는 수는 50입니다.
`check_mesh_limits(doc, *, max_input_vertices)`는 영역 문서의 이 수를 영역을 만들거나 문서를
바꾸지 않고 반환하거나, `MeshLimitError`를 발생시킵니다. 실행이 메시하는 마이크로미터 사본을 셉니다.
문서의 정확한 값으로 만든 µm 프레임(`views.region_mesh`)입니다. 읽지
않은 `Document`(`Document(data)`, `Document.copy()`)는 그 실행처럼 먼저 읽습니다. 자기 수만으로 상한을 넘는 고립된 원은
꼭짓점을 만들기 전에 거절하고 메시지에 그 수의 추정값을(마이크로미터로) 적으므로, `max_input_vertices`를
주면 0에 가까운 `mesh.element_size`는 나눗셈, 오버플로, 메모리 오류가 아니라 `MeshLimitError`를
발생시킵니다. 1e-300 m보다 작은 요소 크기는 reader가 거부하고(`mesh.element_size`의 `E-DOMAIN`),
추정 요소 수가 `mesh.element_count_limit`를 넘는 메시는 `E-MESH-ESTIMATE`로 거부합니다.

**`MeshLimitError`**는 `DocumentError`가 아닌 `ValueError`입니다. 문서는 유효하고, 호출자의 상한이
거절하는 것입니다. `quantity`는 `'input_vertices'`, `'nodes'`, `'triangles'` 중 하나이고, `limit`은
상한, `count`는 정확한 수입니다. 메시가 `max_nodes` 상한에서 멈췄거나 고립된 원 하나만으로
`max_input_vertices`를 넘으면 `count`는 `None`입니다. 메시지는 양, 수, 상한을 명시합니다.

**검증 전: `region_complexity`.** 영역 문서를 검증하면 도형의 불리언 연산을 풀며, 이 비용은 서로
가로지르는 경계가 많을수록 커집니다. 나중 도형이 교차를 덮어 메시에는 하나도 남지 않아도 마찬가지입니다.
변이 서로 64,455번 가로지르는 255점 톱니 다각형 두 개를 작은 직사각형 58개 뒤에 두고 덮개 직사각형
네 개로 덮으면 `Document.from_dict`만 18.5 s와 32 s 걸렸습니다(Linux, Python 3.12, shapely 2.2.0에서 두 번 측정).
`region_complexity(data, *,
max_shapes=None, max_circles=None, max_polygon_points=None)`는 원시 문서(`Document.from_dict` 전에
JSON이 주는 dict)를 읽고 `RegionComplexity(shapes, circles, polygon_points, boundary_crossings)`를
반환합니다.

- `shapes`는 `geometry.shapes`의 길이, `circles`는 형식이 `circle`인 항목 수, `polygon_points`는
  다각형 `points` 길이의 합입니다.
- 이 셋은 길이만으로 셉니다. 하나라도 주어진 최댓값을 넘으면 `boundary_crossings`는 `None`이고
  기하를 만들지 않습니다.
- 그렇지 않으면 `boundary_crossings`는 서로 다른 도형의 경계 선분 쌍 중 제대로 가로지르는 쌍, 곧
  내부가 정확히 한 점에서 만나는 쌍의 수입니다. 끝점에서 닿기, T자 접합, 일직선 겹침은 세지 않습니다.
  직사각형은 변 4개, 원은 simcase가 메시하는 128각형, 다각형은 자기 변으로 봅니다. 각 쌍은 주어진 좌표
  그대로 GEOS의 견고한 방향 판정으로 정합니다. 이는 shapely의 `crosses`가 두 선분에 하는 판정과 같지만,
  끝점이 다른 선분에서 반올림 오차 이내에 있으면 다릅니다. `crosses`는 계산한 교점을 반올림하므로 그런
  교차를 닿기로 볼 수 있습니다. 쌍은 shapely STRtree 질의 한 번으로 찾고, 경계 상자가
  만나는 쌍만 판정합니다. 이 일의 양은 상한이 제한합니다. 도형 64개, 원 16개, 다각형 점
  512개 안의 문서는 선분이 많아야 2748개이므로 판정할 쌍도 많아야 3,774,378개입니다(아래 시험
  참고). 위 예는 한 기계에서 0.04~0.08 s, 더 느린 기계에서 0.07~0.14 s 걸리고, 그 상한 안에서
  찾은 가장 비싼 배치들은 느린 기계에서 0.3~0.8 s(현 별 배치, 곧 변이 모두 한 중심을 지나는
  현인 다각형: 교차 최대 158,868개)와 0.5~1.6 s(대각 부채 배치와 모서리 부채 배치, 아래 참고)
  걸립니다.

잘못된 데이터에서도 예외를 발생시키지 않습니다. 문서, `geometry`, `shapes`의 형식이 틀리면 0을 세고,
dict가 아니거나 형식을 모르거나 좌표가 유한한 수가 아닌 항목은 도형으로(그 점은 점으로) 세지만 선분은
더하지 않습니다. 이런 항목에서는 나중에 `Document.from_dict`가 예외를 발생시킵니다. `DocumentError`이거나,
범위가 부동소수점 수를 넘치는 원이면 shapely의 `GEOSException`입니다. shapely가 교차를 정확히 판정하는
범위를 벗어난 좌표(0이 아니면서 크기가 2^-300 미만이거나 2^300 초과)가 있는 도형은 측정하지 않습니다. 그
선분은 모두 다른 모든 도형의 모든 선분과 가로지르는 것으로 세는 상한이므로, 극단적인 척도로 교차를 숨길
수 없습니다. 그런 도형이 있는 문서는 실제 교차와 상관없이 큰 수를 보고합니다.

이 함수는 문서 자체의 숫자, 곧 `Document.from_dict`가 먼저 푸는 숫자를 셉니다. 실행은 메시하는
마이크로미터 사본(메시와 풀이 참고)에서 도형을 두 번 더 풉니다. 아래 척도 검사가 보이듯 십진 단위
배율은 그 사본에서 정확한 접촉을 다시 반올림할 수 있으므로, 사본의 교차 수는 그런 접촉만큼 이 수와
다를 수 있습니다. 시험의 유효한 밀리미터 문서 22개(메시 크기 세 가지의 두 예제, 영역 고정 문서들, 위의
히터, 교차 배치 세 개)와 위의 숨긴 교차(한 번 측정)에서는 마이크로미터 사본도 같은 수를 셉니다. 가장 비싼
배치 중 두 개는 수가 바뀌지만(158,868이 158,860, 121,634가 121,624), 유효한 문서가 아닙니다.
`Document.from_dict`는 불리언 연산 전에 그 자기 교차 다각형을 거절합니다. 이 측정은 밀리미터 문서에서
한 것입니다. 다른 단위에서는 마이크로미터로 바꾸는 배율이 다른 10의 거듭제곱이고, 유효한 문서도 다를 수
있습니다(시험 문서의 모든 길이를 바꿔 쓴 문서에서 한 번 측정). 맞닿은 8 x 8 직사각형 격자는 미터에서
4, 그 마이크로미터 사본에서 0을 세고, 킬로미터에서는 0과 16입니다. 강판 가장자리에 중심을 둔 히터는
메가미터에서 0과 16입니다.

`tests/simcase/test_region_mesh_limits.py`는 변경 전에 정한 기준으로 메시 상한을 검사하며, 절점 수와 삼각형
수는 저장하지 않고 시험 안에서 측정합니다. 두 예제의 정확한 절점, 삼각형, 루프 꼭짓점 수를 상한으로
주면 상한 없는 실행과 같은 저장 배열과 요약이 나오고, 하나 적으면 풀이기를 호출하기 전에 거절합니다.
각 상한은 혼자서도 동작하고, 영역이 없는 문서와 잘못된 값은 거절하며, 22개 문서에서 이 수는
meshine이 받는 루프 길이의 합과 같습니다. 상한을 마이크로미터 사본과 물리 등록표로 옮길 때 더한 시험은
미리 정한 기준이 아니며, 이 수가 mm, nm, m 문서와 위에서 단위가 수를 바꾸는 문서에서 각 실행이
meshine에 넘기는 영역의 수와 같은지, 검증하지 않은 문서가 그 실행의 수를 받는지, 상한을 받는 종류만
상한을 받는지 검사합니다.
`tests/simcase/test_region_complexity.py`는 작성 전에 정한 기준으로 `region_complexity`를 검사합니다. 수는 직접 센 값과 같고 잘못된 입력에서도 예외가 없습니다.
교차 수는 정확한 접촉이 있는 시드 고정 무작위 문서 12개와 위의 숨긴 교차에서 모든 선분 쌍에 shapely
`crosses`를 적용한 전수 계산과 같습니다. 현실적인 배치(두 예제, 맞닿은 8 x 8 직사각형 격자, 쌓은 띠 64개,
강판 가장자리를 가로지르는 히터 8개)는 교차 256개 이하, 실제로는 최대 16개입니다(가장자리에 중심을 둔
히터는 128각형의 꼭짓점에서만 가장자리와 만나므로 0이고, 0.3 mm 위로 올리면 16번 가로지릅니다).
숨긴 교차는 1024개 넘게 셉니다(0.5 s 안에, 찾은 가장 비싼 배치는 1 s 안에 센다는 시간 기준은
실패했습니다. 아래 참고). 모든 좌표를 1e-6이나 1e6배 해도 수가 같고, 최댓값을 넘으면 아무것도
만들지 않습니다. `crosses`와의 비교는 그 문서들에서는 성립하지만
일반적으로는 아닙니다. 검토에서 선분이 반올림 오차보다 작게 가로질러 `crosses`가 닿기로 보는 문서를
찾았습니다. 그래서 기준을 정한 뒤 추가한 시험이 그런 문서(1e-80~1e80 척도)와 위 문서들에서 이 수를 정확한
유리수 산술과 비교합니다. 기준 하나는 처음 실행에서 실패했습니다. 1e-6과 1e6배 척도에서 가장 비싼 배치들의
수가 바뀌었습니다(다각형 8개인 배치는 158,868이 158,874와 158,860이 되었고, 네 배치 모두 1e-6에서
바뀝니다). 정확한 산술에서는 이 배치들의 원 128각형 꼭짓점이 직사각형 변 위에 있습니다. 부동소수점에서는
이런 접촉이 닿기, 반올림 오차 정도의 교차, 아슬아슬한 빗나감 중 하나가 되고, 십진 배율이 이를 다시
반올림하므로 닿기가 교차가 되거나 교차가 빗나감이 될 수 있습니다. 그래도 수는 모든 척도에서 정확한 산술과
같고, 반올림이 없는 2의 거듭제곱 배율에서는 모든 수가 그대로입니다. 그래서 반올림으로 제대로 된 교차가 될
수 있는 접촉이 있는 배치는 그 검사에서 뺍니다. 실패 뒤에 네 배치에서 원을 직사각형 변에서 떨어지게 옮긴
사본을 그 검사에 추가했고, 이 사본들은 수가 그대로입니다. 시간 기준도 실패했습니다. 처음 기계보다 느린
기계에서 현 별 배치는 시험에서 호출당 0.3~0.8 s가 걸렸고, 26번 실행 중 한 번은 한 호출이
1.015 s로 한도를 넘었습니다. 그 뒤에 찾은 대각 부채 배치(모든 원을 담는 정사각형의 마주 보는 두
모서리 사이를 다각형 변이 지그재그로 오가서, 모든 변의 경계 상자가 모든 원 선분을 담는 배치)는 경계
상자가 만나는 선분 쌍이 약 두 배이고(253만, 256만 대 110만~120만), 같은 기계에서 호출당
0.5~1.6 s가 걸려, 시험 20번 실행의 호출 120번 중 15번이 1 s를 넘었습니다. 그 뒤 검토에서
모서리 부채 배치(다각형이 한 점 건너 한 번씩 그 정사각형의 한 모서리로 돌아와서 모든 변이 그곳에서도
만나는 배치)를 찾았습니다. 이런 쌍이 조금 더 많고(최대 257만), 다각형이 8개이면 만나는 쌍이
가장 많습니다(다른 배치는 많아야 158,906개, 이 배치는 197,824개). 나중에
한 시험 10번 실행에서 이 배치는 호출당 0.5~1.3 s가 걸려 호출 60번 중 7번이 1 s를 넘었고, 대각
부채 배치는 0.5~1.6 s, 60번 중 8번이었습니다. 소유자 결정(2026-10-27)에 따라 시간 기준은
실패로 기록해 두고, 시험은 시간을 출력만 하고 검사하지 않습니다. 대신 상한에서 따라 나오는
결정적인 일의 양 상한을 검사합니다. 도형 64개, 원 16개, 다각형 점 512개 안의 문서는
경계 선분이 많아야 2748개이므로(128각형 원 16개, 점 512개를 모두 가진 다각형 하나, 변 4개인
직사각형 47개이며 시험 문서 하나가 이 수에 닿습니다), STRtree 질의는 많아야 2748²쌍을
돌려주고, 판정하는 쌍은 많아야 3,774,378개이며, 쌍마다
술어 평가는 많아야 다섯 번이고(한 번, 그리고 만나는 쌍이면 끝점 판정 네 번), 나머지 shapely
호출이 만들거나 받는 항목은 많아야 10,356개입니다(선분마다 끝점 둘과 준비된 선 하나, 원마다 중심,
원판, 고리와 그 좌표 129개). 두 쌍 수는 모든 쌍을 판정할 때 나오는 수입니다. 상한 안의 어떤
문서에서도 성립하지만 전수 판정도 이를 지킵니다. 전수 판정을 걸러 내는 것은 shapely 없이 센 수로,
문서마다 경계 상자가 만나는 쌍만 판정하는지 검사합니다. 세지 않는 shapely 호출이 있으면 시험을
실패시키는, shapely 대신 일을 세는 대역이 숨긴 교차, 현 별 배치, 대각 부채 배치 두 개, 모서리
부채 배치 두 개, 상한 안의 시드 고정 무작위 문서 12개(6개는 모든 상한을 채움)에서 이 일을 잽니다.
잰 최댓값은 질의 쌍 2,572,136개, 판정한 쌍 1,249,950개, 술어 평가 2,041,246번으로 상한의 약
3분의 1 이하입니다. 이 상한은 시간이 아니라 일을 제한합니다. 쌍당 시간은 기계에 따라 다릅니다.

## 한계

- **점으로만 닿은 물체**가 넘기는 열은 메시에 따라 다르며, 정상 문서와 과도 문서에서 `W-CONTACT-WITHOUT-AREA`가 [알립니다](thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체).
- Studio는 정상·과도 영역 문서를 Studio의 영역 한도(도형·원·다각형 점·경계 교차·루프
  꼭짓점, 이어서 절점·요소 수) 안에서 검증·실행·표시합니다.
  [정상 Studio, 영역 문서](thermal_studio.md#영역-문서)를 참고하세요.
- 구간 상수 등방 물성, 경계면 완전 접촉.
- 다른 경계에 닿거나 얕게 가로지르는 원, 뾰족한 다각형 꼭짓점 옆의 삼각형은 어느 영역에서든 입력
  모서리만큼, 또는 조금 더 날카로울 수 있습니다(14° 다각형 모서리 옆에서 13.0° 측정). meshine이
  해결하지 못하는 입력은 오류로 끝납니다(메시와 풀이 참고).
- 단위 깊이(`depth: null`) 또는 `geometry.depth`로 준 깊이의 평면 기하. 내장 재료의 열 물성 없음.

### 길이 정규화 회귀

`tests/simcase/test_thermal_length_canonical.py`는 원점이 이동된 영역에 직사각형·고립 원·다각형,
배경·도형별 요소 크기를 넣고 도형 숫자를 mm, m, um, nm으로 쓴 경우를 비교합니다(형식 0.3에는 사용자
정의 길이 단위가 없음). 정상 열유속·대류 하중과 과도 affine 초기장을 통해 두 풀이 경로를 검사합니다.
모든 수치 저장 배열·영역/재료 배정·경계 태그·요약 값이 정확히 같아야 하며(`minimum_triangle_angle`만
1e-12 이내, 메시와 풀이 참고) 원문 모델을 보존해야 합니다.
기존 층상 벽 해석해 수렴 시험도 계속 필수입니다.

## VTU와 PVD 내보내기

`simcase[export]`(meshio, MIT)를 설치하면 저장한 영역 결과를 ParaView에서 볼 수 있습니다.
`export_fields(fields_npz, output, *, time_index=-1)`는
`thermal2d-p1-node-cell-regions-v2`, `thermal-axisymmetric-p1-node-cell-regions-v2`(점은 (r, z), 열량은
W 단위 전체 회전 전력) 및 과도 `thermal2d-transient-p1-node-cell-regions-v2`,
`thermal-axisymmetric-transient-p1-node-cell-regions-v2`를 받습니다.
`export_time_series(fields_npz, output_dir, *, name="fields")`는 과도 배치를 받아
저장된 시각마다 VTU를 만들고 정확한 `time`(초)을 기록한 PVD 컬렉션으로 연결합니다.
두 함수 모두 솔버를 다시 실행하거나 저장 결과를 바꾸지 않습니다. 형식 0.3 이전에 저장한 결과
(`-regions-v1` 배치)는 이름으로 거부합니다(`RETIRED_LAYOUTS`).

```python
from simcase import Document, run
from simcase.export import export_fields, export_time_series

# Run from the repository root, with new output paths.
steady = run(Document.load("examples/simcase/thermal_regions.json"), verbose=False)
steady_dir = steady.save("out/region-steady")
export_fields(steady_dir / "fields.npz", "out/region-steady/view.vtu")
transient = run(Document.load("examples/simcase/transient_thermal_regions.json"), verbose=False)
transient_dir = transient.save("out/region-transient")
export_fields(transient_dir / "fields.npz", "out/region-transient/initial.vtu", time_index=0)
export_time_series(transient_dir / "fields.npz", "out/region-transient/paraview")
```

ParaView에서 `view.vtu` 또는 `paraview/fields.pvd`를 엽니다. **셀** 배열
`triangle_regions`로 색을 지정하면 같은 재료를 쓰는 영역도 구분할 수 있고,
`temperature`로 색을 지정하면 절점 온도를 봅니다. ID는 원래
`summary.json["region_names"]`의 0부터 시작하는 인덱스이며,
`summary.json["regions"][name]["material"]`이 재료를 가리킵니다. 같은 summary가 NPZ
메타데이터에도 있습니다. 각 VTU의 FieldData에는 `units`(내보낸 각 배열의 단위, `field_units`와 같음)와
`conventions`(부호가 있는 배열의 부호 문장)가 있습니다. 이름·물성·경계 태그는 VTU에 복사하지
않으므로 의미를 확인하려면 원래 NPZ/summary를 보관하십시오.

| VTU 위치 | 배열과 단위 |
|---|---|
| 점 좌표 | `node_coordinates`, z = 0으로 확장; 기하 길이 단위와 무관하게 m |
| 점 데이터 | `temperature`(K); 저장된 절점 열량·반력·잔차·저장률(단위 깊이당 W/m; 축대칭 결과는 W) |
| 셀 데이터 | `heat_flux`(W/m², z 성분 0); `triangle_regions`(정수, 단위 없음) |

정상 영역 내보내기는 `generated_heat_rate_per_depth`, `reaction_heat_rate_per_depth`,
`residual_heat_rate_per_depth`, `outward_prescribed_heat_rate_per_depth`,
`ambient_convective_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`,
`applied_heat_rate_per_depth`를 포함합니다. flux/대류 부호 및 바깥 변 경계조건은 위 설명과 같습니다.
과도 내보내기는 `generated_heat_rate_per_depth`를 포함하며 반력·잔차·`heat_storage_rate_per_depth`는
두 번째 저장 시각부터만 존재합니다. 초기 시각의 율을 만들어 넣지 않습니다. 저장 열 같은 영역 전체
이력, 경계 절점 부분집합, 이름은 NPZ/summary에 남습니다. 점/셀 보간이나 영역 번호 변경은 없습니다.

기존 VTU는 거부하고 시계열 폴더는 새것이거나 비어 있어야 합니다. 시계열 쓰기에 실패하면
이번 호출이 만든 파일을 정리합니다. `triangle_regions`가 없거나 정수가 아니거나 음수이거나
크기가 맞지 않으면 출력 생성 전에 거부합니다. 유효한 `save()` 결과를 위한 내보내기이며
임의 NPZ의 전체 검증기는 아닙니다. restart·과도 flux/Robin 입력은 지원하지 않습니다. 같은 배열은
`export_xdmf`가 XDMF 파일 하나로 씁니다([XDMF](overview.md#xdmf와-abaqusnastran-메시)).
별도 직사각형 정상 `boundary-v3` 배치는 같은 함수가 자체 배열로 내보냅니다([개요](overview.md#paraview로-보기)).

`tests/simcase/test_export_regions.py`는 내보낸 모든 배열과 NPZ, 모든 저장 시각, 초기율
부재, 재료 ID와 구별되는 영역 ID, FieldData 블록, 기존 출력 보호와 실패 정리를 검증합니다. 같은
수치 환경에서 위 길이 정규화 조건을 충족하는 mm/m/um/nm 문제는 정확히 같은 SI 내보내기
배열을 내야 합니다. 이 소비자 시험은 Linux·macOS·Windows 설치 휠에서도 실행합니다.
