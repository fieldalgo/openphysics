# CAD 문서 버전 6: 재료, 바디 사이 경계면, 모든 모델의 메시, 정상 열해석

[English](../../../../../packages/simcase/cad_document_v6.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 5](cad_document_v5.md)

**상태: 계획된 계약.** 이 문서는 Studio CAD 4단계, 곧 버전 5가 만들 수 있는 모든 모델의 메시와
정상 열해석의 계약입니다. Studio와 CAD 작업기는 아직 버전 6을 읽거나 쓰지 않습니다. 12절의 갈래가
구현하고, 인수 사례는 갈래와 따로 등록합니다. 나중에 계약을 고칠 수 있습니다. 고치는 변경은 이 문서와
영어 문서, 영향을 받는 시험을 함께 고칩니다.

버전 6은 [버전 5](cad_document_v5.md)를 넓힙니다. 버전 5의 스케치, 피처, 면 출처, 참조, 변경 기록과
편집 작업, 버전 4의 식별자, 단위, 이전 규칙과 실행 취소 규칙을 그대로 둡니다. 이 문서가 다시 적지
않은 규칙은 버전 5의 해당 절(그리고 그것을 거쳐 버전 4의 해당 절)이 그대로 적용됩니다. 버전 6이 더하는
것:

- 재료, 그리고 바디마다 재료·열원 밀도·메시 크기;
- 면이 넓이를 두고 맞닿은 바디 사이의 경계면: 접합(열이 지나가고 경계면에서 온도가 하나) 또는
  분리(열이 지나가지 않음);
- 고정 온도 옆에 대류, 열유속, 국부 메시 크기 조건;
- 모든 모델의 메시: 여러 바디, 곡면, 구멍 난 면. 곡면은 정확한 곡면 위에서 표본을 뽑습니다(작업기
  `--plc` 버전 2);
- 바디마다 재료를 쓰는 정상 열해석, 그리고 모든 입력과 버전을 남기고 면·조건·경계면·바디별 열량을
  알려 주는 결과 기록.

바디 사이 접촉 전도도, 과도 열, 줄 발열, 구조, STEP 교환은 이 버전에 없습니다.

## 1. 문서

```json
{
  "format": "openphysics-cad",
  "version": 6,
  "name": "Two-layer wall",
  "unit": "mm",
  "next_id": 12,
  "workplanes": [{"id": "wp5", "on_face": "body3/extrude2/sketch1/end", "offset": 0}],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "XY", "points": [], "lines": [], "arcs": [],
     "circles": [], "constraints": []},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 5, "flip": false},
    {"op": "sketch", "id": "sketch4", "plane": "wp5", "points": [], "lines": [], "arcs": [],
     "circles": [], "constraints": []},
    {"op": "extrude", "id": "extrude6", "sketch": "sketch4", "body": "body7", "operation": "new",
     "depth": 3, "flip": false}
  ],
  "materials": [
    {"id": "mat8", "name": "Steel", "thermal_conductivity": 45},
    {"id": "mat9", "name": "Insulation", "thermal_conductivity": 0.04}
  ],
  "bodies": [
    {"body": "body3", "material": "mat8"},
    {"body": "body7", "material": "mat9", "mesh_size": 1}
  ],
  "interfaces": [],
  "conditions": [
    {"id": "cond10", "kind": "fixed_temperature", "kelvin": 400,
     "faces": ["body3/extrude2/sketch1/start"], "unresolved": []},
    {"id": "cond11", "kind": "convection", "coefficient": 10, "ambient_kelvin": 300,
     "faces": ["body7/extrude6/sketch4/end"], "unresolved": []}
  ]
}
```

스케치는 여기서 줄였습니다(빈 목록; 실제로는 각각 직사각형). `wp5`는 `extrude2`의 `end` 끝면 위에
있으므로 두 번째 층이 첫 층 위에 섭니다. 두 바디는 그 끝면에서 맞닿고, `interfaces` 항목이 없으므로
접합입니다(5절).

키는 보인 순서로 씁니다. `materials`, `bodies`, `interfaces`는 필수이고 비었으면 `[]`로 씁니다. 읽는
쪽은 모든 수준에서 모르는 키와 지원보다 새 `version`을 거부합니다(`CAD_VERSION_NEWER`, 버전 5와 같음).
선택 키는 기본값과 다를 때만 써서 저장이 바이트 단위로 같게 합니다.

## 2. 식별자

버전 5의 2절이 적용됩니다. 재료는 접두어 `mat`을 쓰고, ID는 다른 ID처럼 `next_id`에서 받습니다.
바디는 그것을 만든 `new` 피처가 준 ID로 부릅니다(버전 5의 6절).

## 3. 단위

길이와 각도에는 버전 5의 3절이 적용됩니다. 더하여:

- `bodies[].mesh_size`와 `mesh_size` 조건의 `size`는 문서 단위의 길이이고, 밀리미터로 바꾸어
  10⁻⁵–10⁶ mm입니다. 단위를 바꾸면 다른 길이처럼 비율대로 바뀝니다.
- 물리 값은 문서 단위와 상관없이 고정된 SI 단위이고, 단위를 바꿔도 그대로입니다: 열전도율 W/(m·K),
  열원 밀도 W/m³, 대류 계수 W/(m²·K), 열유속 W/m², 온도 K.

| 필드 | 단위 | 범위 |
|---|---|---|
| `thermal_conductivity` | W/(m·K) | (0, 10⁵] |
| `heat_source_density` | W/m³ | [0, 10¹²], 기본 0 |
| `coefficient`(대류) | W/(m²·K) | (0, 10⁶] |
| `ambient_kelvin`, `kelvin` | K | [1, 2000] |
| `flux` | W/m², 고체 안쪽이 양수 | 유한, \|flux\| ≤ 10⁹ |

범위 밖의 값은 그 경로에서 `CAD_SCHEMA`입니다.

## 4. 재료와 바디 설정

**재료.** `materials`는 `{"id", "name", "thermal_conductivity"}`의 목록입니다. `name`은 공백만이 아닌
1–80자의 글자이고, 같은 이름이 있어도 됩니다. 쓰지 않는 재료가 있어도 됩니다.

**바디 설정.** `bodies`는 바디마다 많아야 한 항목, `{"body", "material"}`과 선택 키
`heat_source_density`, `mesh_size`의 목록입니다:

- `body`는 앞선 `new` 피처가 만든 바디여야 하고(아니면 `/bodies/<i>/body`에서 `CAD_ID_UNKNOWN`),
  `boolean`이 소비하지 않았어야 합니다(아니면 `/bodies/<i>`에서 `CAD_FEATURE_ORDER`, `params`는 버전 5의
  6절처럼 `{"body", "consumed_by"}`). 같은 바디의 두 번째 항목은 그 항목에서 `CAD_SCHEMA`입니다.
- `material`은 `materials`의 재료를 가리켜야 합니다(아니면 `/bodies/<i>/material`에서
  `CAD_ID_UNKNOWN`).
- `heat_source_density`는 바디 전체의 고른 체적 열원입니다.
- `mesh_size`는 그 바디의 요소 크기 상한입니다(8절).

항목이 없는 바디도 모델링, 저장, 메시는 되지만 열해석은 `CAD_MATERIAL_MISSING`과 `params.body`로
거부합니다(9절). 이 검사는 문서만 읽으므로 Studio와 작업기가 똑같이 거부합니다.

## 5. 바디 사이 경계면

한 바디의 면과 다른 바디의 면이 바깥 법선이 서로 반대인 같은 곡면 위에 있고 넓이를 두고 겹치면 두
바디가 **맞닿는다**고 합니다(겹치는 곳이 접촉 영역). 모서리나 점만 공유하는 바디는 맞닿지 않습니다.
부피가 겹치는 바디는 메시에서 거부합니다(8절). 맞닿는지는 작업기가 형상으로 정하고 문서에 저장하지
않습니다.

맞닿는 바디 쌍마다 상태가 있습니다:

- **접합**(기본): 접촉 영역으로 열이 지나가고 그 위에서 온도가 이어집니다. 메시는 접촉 영역에서 절점을
  공유합니다.
- **분리**: 접촉 영역으로 열이 지나가지 않고, 양쪽이 거기서 단열입니다. 메시는 두 쪽에 공유하지 않는
  겹친 절점을 둡니다.

`interfaces`는 접합이 아닌 쌍을 적습니다: `{"bodies": [<a>, <b>], "state": "separated"}`. 각 바디는
4절처럼 검사합니다. 두 바디는 서로 달라야 하고, 한 쌍은 어느 순서로든 한 번만 나옵니다(아니면
`CAD_SCHEMA`). 지금 모델에서 맞닿지 않는 두 바디의 항목은 남겨 두고 효과가 없습니다. 그래서 치수를 바꿔
두 바디가 떨어졌다 다시 붙어도 사용자의 선택이 남습니다. 맞닿지 않는 바디 사이로는 상태와 상관없이 열이
지나가지 않습니다.

**면의 덮인 부분.** 접촉 영역은 바깥 경계가 아닙니다. 면에서 어떤 접촉 영역에도 들지 않은 부분이 그 면의
**드러난 부분**입니다. 열 조건(6절)은 각 면의 드러난 부분에 적용되고, 결과는 그 부분을 지나는 열량을
알려 줍니다. 드러난 부분이 없는 면을 가리키는 열 조건은 메시나 풀이 때 `CAD_CONDITION_INTERFACE`와
`params.face`로 거부하고, 모델은 계속 편집할 수 있습니다. `mesh_size` 조건은 덮인 부분을 포함한 면
전체에 적용됩니다.

## 6. 조건

조건은 버전 4의 6절처럼 `{"id", "kind", <값 필드>, "faces", "unresolved"}`입니다. 버전 6의 종류는
넷입니다:

| 종류 | 값 필드 | 뜻 |
|---|---|---|
| `fixed_temperature` | `kelvin` | 면의 드러난 부분의 온도 |
| `convection` | `coefficient`, `ambient_kelvin` | 고체 안쪽으로 `coefficient × (ambient_kelvin − T)`의 열유속 |
| `heat_flux` | `flux` | 고체 안쪽으로 고른 열유속(음수면 바깥으로) |
| `mesh_size` | `size` | 그 면의 요소 크기(8절) |

앞의 셋이 **열 조건**입니다. 열 조건이 없는 면은 단열입니다.

- **겹침.** 한 면은 열 조건 하나와 `mesh_size` 조건 하나에만 들 수 있습니다. 이를 어긴 문서는
  `CAD_CONDITION_OVERLAP`과 `params.face`로 거부하고, 이를 어기게 될 편집 작업은 거부하며 문서를
  바꾸지 않습니다.
- **선택 하나에 값 하나.** 한 종류의 값을 선택에 적용하는 규칙은 버전 4의 6절을 따르되, "조건"을 "같은
  종류의 조건"으로 읽습니다. 다른 종류의 열 조건에 든 면이 선택에 있으면 `CAD_CONDITION_OVERLAP`으로
  거부합니다. 사용자는 먼저 그 면을 그 조건에서 뺍니다. Studio는 빼기와 새 값을 한 동작으로 제공할 수
  있고, 그러면 기록 한 단계입니다.
- **면 따라가기.** 버전 4의 6절 이전 규칙과 버전 5의 7절 변경 기록은 모든 종류에 똑같이, 한 경로
  `changeRecord → applyChangeRecord`로 적용됩니다.
- **막기.** 어떤 종류든 `unresolved`가 비지 않은 조건은 버전 4의 6절처럼 `CAD_UNRESOLVED`로 메시와
  풀이를 막습니다.
- 조건은 어떤 곡면 종류의 면이든, 어느 바디의 면이든 가리킬 수 있습니다.

## 7. 편집 작업과 실행 취소

버전 5의 9절이 적용됩니다: 사용자 동작 하나가 기록 한 단계이고, 성공한 재생만 기록하며, 실행 취소와 다시
실행은 바이트까지 같은 JSON을 되돌립니다. 버전 6은 다음 작업을 더하고, 각각 기록 한 단계입니다:

- 재료 추가, 이름 바꾸기, 열전도율 바꾸기, 지우기. 바디 항목이 가리키는 재료를 지우면
  `CAD_FEATURE_IN_USE`와 `params.material`로 거부합니다;
- 고른 바디들의 재료, 열원 밀도, 메시 크기 정하기(바디마다 항목 하나, 없으면 만듦);
- 맞닿은 바디 쌍의 상태 정하기;
- 고른 면들에 어떤 종류의 조건이든 적용하거나 빼기(6절).

피처 편집은 같은 기록 단계 안에서 `bodies`와 `interfaces`를 맞춥니다:

- 바디를 소비되게 만드는 편집(`boolean` 추가나 옮기기, `new` 피처의 `operation` 바꾸기)은 그 바디의
  항목과 그 바디를 가리키는 경계면을 지우고, Studio는 어떤 재료 지정을 지웠는지 알려 줍니다;
- 바디를 만드는 `new` 피처를 지우면 그 바디의 항목과 경계면을 지웁니다;
- 실행 취소는 문서의 나머지와 함께 이것들을 되돌립니다.

## 8. 모든 모델의 메시

**범위.** 재생되는 모든 모델을 메시할 수 있습니다: 바디 하나 또는 여럿, 버전 5의 7절의 모든 곡면 종류의
면, 고리가 몇 개든 있는 면. 모델은 메시 전에, `CAD_UNRESOLVED` 다음으로, `CAD_MESH_UNSUPPORTED`와
`params.reason`으로 거부할 수 있습니다:

- `overlap`: 두 바디의 부피가 겹침(`params.bodies`); 사용자는 합치거나, 빼거나, 옮깁니다;
- `contact`: 두 바디가 곡면 종류 `other`의 면에서 맞닿음; 이 버전은 그 접촉 영역을 계산하지 못함
  (`params.bodies`);
- `surface`: 작업기가 아래 허용오차 안에서 면의 표본을 뽑지 못함(`params.face`, 면의 참조 또는
  `?<body>/<n>` 태그).

여럿이 해당하면 이 순서로 첫 번째를 줍니다. 이 거부는 모델의 오류가 아니므로 모델은 계속 편집하고
저장할 수 있습니다.

**크기.** 바디 b의 점 x에서 목표 요소 크기는

`size(x) = min(h, mesh_size(b), mesh_size 면 f 전체에 대한 min(size_f + d(x, f) / 2))`

입니다. `h`는 실행의 목표 크기(mm), `mesh_size(b)`는 바디의 값(없으면 상한 없음), `size_f`는 면 f의
`mesh_size` 조건의 `size`, `d(x, f)`는 x에서 그 면까지의 거리입니다. 문서 단위의 크기는 먼저
밀리미터로 바꿉니다. 요소 한도를 넘을 크기 분포는 지금처럼 `CAD_MESH_LIMIT`으로 거부합니다.

**곡면과 곡선 모서리.** `--plc` 요청은 `h_mm`과, 선택으로 `curve_tolerance_mm`을 싣습니다. 허용오차는
양수이며 `h_mm` 이하여야 합니다. 작업기는 곡선 모서리를 선분으로, 평면이 아닌 면을 꼭짓점이 정확한
모서리나 곡면 위에 있는 삼각형으로 나눕니다:

- 선분이나 삼각형 변은 그 가운데 점의 크기보다 길지 않습니다;
- `curve_tolerance_mm`이 있으면, 선분이나 삼각형의 어느 점도 정확한 곡선이나 곡면에서 그보다 멀지
  않습니다(현 편차);
- 모서리는 한 번만 나누고, 그 모서리를 쓰는 두 면과 그 모서리에서 맞닿는 두 바디가 같은 표본을
  씁니다.

곡면의 삼각형은 **고정**됩니다: 메시 생성기는 그 삼각형과 변에 점을 더하지 않습니다
(`meshloom.generate3d`의 `locked_facets`). 그래서 곡면의 모든 경계 절점은 정확한 곡면 위에 있습니다.
평면은 고리를 모두 가진 facet 하나이고 바깥 고리가 먼저입니다. 그 곡선 모서리는 표본을 싣고, 메시
생성기는 거기에 점을 더할 수 있습니다.

허용오차가 없으면 현 편차는 크기만으로 정해져 곡률 반지름 ρ에서 약 `size² / (8ρ)`입니다. 그래서 기하
오차가 P1 오차처럼 크기의 제곱으로 줄고, 메시 수렴 시험은 차수를 유지합니다. 허용오차가 걸리면 굵은
크기에서 편차를 막지만, 그때 기하 오차는 허용오차에 비례해서만 줄어듭니다. 작업기는 실제로 이른 편차를
알려 줍니다(아래 `curved`).

**접촉 영역.** 맞닿는 쌍마다 작업기는 접촉 영역을 계산하고 그 윤곽을 두 면의 facet에 새깁니다. PLC에서만
그렇게 하고, 모델의 면, 참조, 면 표는 바뀌지 않습니다. 접촉 영역은 두 바디가 공유하는 facet이 됩니다.

**PLC 버전 2.** 작업기의 `--plc` 응답은 프로토콜 4의 `bodies` 옆에 다음을 담습니다:

```json
"plc": {"version": 2, "vertices_mm": [[x, y, z]], "facets": [[[0, 1, 2]]], "tags": ["body3/extrude2/sketch1/start"],
        "locked": [5, 6], "regions": [{"body": "body3", "seed_mm": [x, y, z]}],
        "contacts": [{"bodies": ["body3", "body7"], "tag": "~body3|body7", "area_mm2": 600}],
        "curved": [{"tag": "body3/hole4/sketch3/wall/p5", "deviation_mm": 0.0012}]}
```

- `facets[i]`는 꼭짓점 번호 고리의 목록이고 바깥 고리가 먼저입니다. `tags[i]`가 그 이름입니다. 면의
  드러난 부분의 facet은 그 면의 참조로, 참조가 없는 면은 `?<body>/<n>`(버전 5의 10절)으로 이름을
  붙입니다. 한 면이 같은 이름의 facet을 여럿 가질 수 있습니다. 접촉 영역의 facet은 `~<a>|<b>`이고,
  a와 b는 그 `new` 피처가 `commands`에 나오는 순서입니다.
- `locked`는 곡면 facet의 번호입니다.
- `regions`는 `bodies` 순서로 바디마다 엄밀히 안쪽에 있는 점 하나를 줍니다.
- `contacts`는 맞닿는 쌍 전부를 그 이름, 그리고 면 넓이처럼 정확한 곡면 위에서 적분한 접촉 넓이와 함께
  적습니다.
- `curved`는 곡면마다 그 이름과, 삼각형의 점에서 정확한 곡면까지 가장 먼 거리(`deviation_mm`, 작업기가
  잼)를 적습니다.

**메시 뒤 검사.** 모든 사면체의 부피가 양수이고, 모든 영역과 이름이 있고, 측정값이 모델과 맞을 때만
메시를 받아들입니다:

- 각 바디 사면체의 부피와 바디의 정확한 부피의 차이는 `10⁻⁶ × V + Σ A_f × d_f` 이하(바디의 곡면 f마다
  정확한 넓이 `A_f`와 `deviation_mm` `d_f`);
- 각 면의 경계 삼각형 넓이(드러난 부분과 덮인 부분의 합)와 정확한 넓이의 차이는 평면이면
  `10⁻⁶ × A`, 곡면이면 `10⁻² × A` 이하;
- 각 접촉 이름의 넓이와 `area_mm2`의 차이도 같은 한계 이하.

검사에 실패하면 `CAD_MESH_QUALITY`와 `params` `{"reason", "body", "face"}`로 거부합니다(`reason`은
`orientation`, `missing`, `volume`, `area` 중 하나; `face`는 넓이일 때만). 이것은 메시를 받아들이는
한계이지 정확도 목표가 아닙니다. 인수 사례는 자기 기준을 따로 정합니다.

**메시 키.** 키가 같으면 메시를 다시 씁니다. 키는 버전(커널, 프로토콜, PLC, 어댑터, meshloom), 설정
(`h_mm`, 있으면 `curve_tolerance_mm`, 품질, alpha), PLC, 바디 메시 크기, `mesh_size` 조건과 그 면, 분리된 쌍의
집합을 포함합니다. 재료, 열원, 열 조건의 값과 면은 포함하지 않으므로 그것만 바꾸면 같은 메시로 다시
풉니다.

## 9. 정상 열해석과 결과

**입력.** 풀이는 문서에서 바디마다 재료와 열원 밀도, 열 조건, 경계면 상태를, 실행에서 `h_mm`과
있으면 `curve_tolerance_mm`을 받습니다. 버전 6 문서의 실행 요청이 열전도율이나 열원 밀도도 실으면 그 요청
필드에서 `CAD_SCHEMA`로 거부해, 문서만이 값의 출처가 되게 합니다.

**거부 순서.** `CAD_UNRESOLVED`, `CAD_MESH_UNSUPPORTED`, `CAD_CONDITION_OVERLAP`,
`CAD_CONDITION_INTERFACE`, `CAD_MATERIAL_MISSING`, `CAD_HEAT_ANCHOR` 순서로 해당하는 첫 번째를 주고,
각각 문서 순서로 첫 문제 항목을 가리킵니다.

**고정점.** 접합된 접촉 영역으로 이어진 바디들이 열 묶음입니다. 묶음마다 `fixed_temperature`나
`convection` 조건이 있는 드러난 면이 적어도 하나 있어야 하고, 없으면 `CAD_HEAT_ANCHOR`와
`params.bodies`(문서 순서의 그 묶음 바디들)로 거부합니다.

**방정식.** 각 바디에서 바디의 열전도율 k와 열원 밀도 q로 `−div(k grad T) = q`. 고정 온도, 대류,
열유속은 그 조건의 면의 드러난 부분에, 나머지는 단열이고 분리된 쌍의 덮인 부분도 단열입니다. 사면체는
버전 4처럼 선형(P1)입니다.

**결과 기록.** 실행은 버전 5 기록처럼 `{"result": "cad-steady-heat-v3", "run", "document",
"settings", "mesh_key", "mesh", "versions", "values", "maps", "field", "surface"}`를 저장하고:

- `settings`: `h_mm`, 그리고 있으면 `curve_tolerance_mm`(열전도율은 문서에 있으므로 없음);
- `versions`: 메시 키의 버전들, `galerkin`, `heat_adapter: 3`;
- `values`:
  - `outward_w`: 면 참조마다 드러난 부분을 지나 고체 밖으로 나가는 열량(W);
  - `conditions_w`: 조건 ID마다 그 면들의 합;
  - `interface_w`: 접촉 이름 `~<a>|<b>`마다 a에서 b로 가는 열량(분리면 0);
  - `bodies`: 바디마다 `generated_w`, `volume_mm3`, `minimum_k`, `maximum_k`;
  - `balance_w`: 모든 `outward_w`의 합에서 모든 `generated_w`의 합을 뺀 값, 풀이기 정밀도까지 0;
- `field.boundary_faces`: 버전 5처럼 면 참조마다 그 드러난 부분 하나씩; 내부 이름(`?…`, `~…`)은 쓰지
  않습니다.

**이력.** 결과는 그것이 담은 문서의 것입니다. 문서의 형상, 메시 설정, 물리가 바뀌면 Studio는 이전 결과를
이전 문서로 계산한 것으로 표시해 이력에 두고, 지금 문서의 결과로 보이지 않습니다.

## 10. 거부 코드

버전 5의 11절 코드가 적용됩니다. 새로 생기거나 바뀐 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_MESH_UNSUPPORTED` | `params.reason`은 이제 `overlap`, `contact`, `surface`(8절); `bodies`, `curved`, `inner_loop`는 더 주지 않음 |
| `CAD_MESH_QUALITY` | 8절 검사에 실패한 메시; `params` `{reason, body, face}` |
| `CAD_MATERIAL_MISSING` | 재료가 없는 바디가 있는 모델의 열해석; `params.body` |
| `CAD_CONDITION_INTERFACE` | 드러난 부분이 없는 면의 열 조건; `params.face` |
| `CAD_HEAT_ANCHOR` | 고정점 없는 열 묶음 `params.bodies`가 더해짐 |
| `CAD_CONDITION_OVERLAP` | 한 면의 열 조건 둘이나 `mesh_size` 조건 둘에도 |
| `CAD_FEATURE_IN_USE` | 쓰이는 재료 지우기에도; `params.material` |

코드를 더하는 변경은 두 언어의 이 표에 그 코드를 더합니다.

## 11. 호환

- **읽기.** 읽는 쪽은 버전 1–6을 받습니다. 버전 1–4는 버전 5의 12절처럼 버전 5로 올리고, 버전 5는 버전
  6으로 올립니다: `version`이 6이 되고 `materials`, `bodies`, `interfaces`가 `[]`로 더해집니다.
  명령, 참조, 조건, ID, `next_id`는 그대로입니다.
- **저장**은 버전 6을 씁니다. 올린 파일은 원래 파일과 같은 측정값, 참조, 조건으로 재생됩니다. 메시는 되고,
  바디에 재료를 주면 풀립니다.
- **이전 Studio**는 버전 5까지 읽고 버전 6은 `CAD_VERSION_NEWER`로 거부합니다.
- **저장된 결과**의 종류 `cad-steady-heat-v1`과 `-v2`는 담은 문서와 설정을 그대로 둡니다. 다시 계산하면
  문서를 메모리에서 올리고, 그 한 바디에 저장된 `conductivity`와 저장된 열원 밀도를 가진 재료를 주므로,
  다시 계산한 값이 맞습니다.

## 12. 누가 무엇을 바꾸는가

| 갈래 | 맡는 파일 | 내놓는 것 |
|---|---|---|
| A — 스키마와 편집 | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, `workspace-cad-features.mjs`, `workspace-cad-boundaries.mjs`, 새 `workspace-cad-physics.mjs`, `tools/studio_cad/document.rs`, `cad_replay.py` 입력 검사, `workspace-cad-heat-record.mjs` | 버전 6 읽기·검사·저장; 버전 5에서 올리기; 문서에서의 3–7절: 재료, 바디 항목, 경계면, 조건 종류와 겹침, 7절의 작업과 그 거부; `-v3` 기록 읽기 |
| B — 작업기 PLC | 새 `tools/studio_cad/plc.rs`, `features.rs`의 `for_mesh` 갈래, `faces.rs`의 `mesh_reason` | `--plc` 버전 2: 곡선 모서리와 곡면의 표본, 구멍 난 facet, 씨앗점이 있는 여러 바디, 접촉 영역과 그 새김, `overlap`·`contact`·`surface` 거부 |
| C — 메시와 풀이 | `cad_mesh.py`, `cad_heat.py`, 그리고 이들이 쓰는 `thermal3d.py`의 공용 도우미 | 크기 분포와 고정 facet을 쓰는 다중 영역 메시; 분리된 접촉 영역의 절점 나누기; 검사와 `CAD_MESH_QUALITY`; 바디와 면마다 재료, 열원, 대류, 열유속; 고정점; `-v3` 기록과 메시 키; v1·v2 기록 다시 계산 |
| D — Studio | `workspace-cad-panel.mjs`, `workspace-cad-heat.mjs`, `workspace-cad-mesh.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, `workspace-model3d-view.mjs`의 CAD 연결, 새 `workspace-cad-materials.mjs` | 재료와 바디 설정, 경계면 상태, 면의 조건 종류와 메시 크기, 면·조건·경계면·바디별 결과, 이전 결과의 이력, 새 거부의 영어·한국어 문구 |

`workspace-cad-changes.mjs`, `workspace-cad-history.mjs`, `workspace-cad-selection.mjs`는 버전 5의 동작을
유지합니다. 그중 하나를 바꿔야 하는 갈래는 이 문서를 통해 맞춥니다. B와 C는 이 문서가 정한 PLC 버전 2에서
만납니다. C는 시험용 PLC를 스스로 만들어 먼저 시작할 수 있습니다. 인수 사례와 독립 기대값은 네 갈래와
따로 등록합니다.

## 13. 구현 메모

위 규칙을 구현이 어떻게 읽는지 적는 메모는 구현 갈래가 여기에 더합니다.
