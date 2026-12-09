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
  프로토콜 5와 `--plc` 버전 2);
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
    {"id": "bc10", "kind": "fixed_temperature", "kelvin": 400,
     "faces": ["body3/extrude2/sketch1/start"], "unresolved": []},
    {"id": "bc11", "kind": "convection", "coefficient": 10, "ambient_kelvin": 300,
     "faces": ["body7/extrude6/sketch4/end"], "unresolved": []}
  ]
}
```

스케치는 여기서 줄였습니다(빈 목록; 실제로는 각각 직사각형). `wp5`는 `extrude2`의 `end` 끝면 위에
있으므로 두 번째 층이 첫 층 위에 섭니다. 두 바디는 그 끝면에서 맞닿고, `interfaces` 항목이 없으므로
접합입니다(5절).

키는 보인 순서로 씁니다. `materials`, `bodies`, `interfaces`는 필수이고 비었으면 `[]`로 씁니다. 읽는
쪽은 모든 수준에서 모르는 키와 지원보다 새 `version`을 거부합니다(`CAD_VERSION_NEWER`, 버전 5와 같음).
선택 키는 기본값과 다를 때만 써서 저장이 바이트 단위로 같게 합니다. 기본값으로 읽힌 키(예:
`"heat_source_density": 0`)는 받아들이고 쓰인 대로 둡니다. 버전 5가 `construction: false`를 두는 것과
같습니다.

## 2. 식별자

버전 5의 2절이 적용됩니다. 재료는 접두어 `mat`을 쓰고, 조건은 접두어 `bc`를 그대로 씁니다. ID는 다른
ID처럼 `next_id`에서 받습니다. 바디는 그것을 만든 `new` 피처가 준 ID로 부릅니다(버전 5의 6절).

## 3. 단위

길이와 각도에는 버전 5의 3절이 적용됩니다. 더하여:

- `bodies[].mesh_size`와 `mesh_size` 조건의 `size`는 문서 단위의 길이이고, 버전 5의 치수처럼
  밀리미터로 바꾸어 10⁻⁵–10⁶ mm인지 검사합니다. 단위를 바꾸면 다른 길이처럼 비율대로 바뀝니다.
- 물리 값은 문서 단위와 상관없이 고정된 SI 단위이고, 단위를 바꿔도 그대로입니다: 열전도율 W/(m·K),
  열원 밀도 W/m³, 대류 계수 W/(m²·K), 열유속 W/m², 온도 K. Studio는 온도를 K로 보이고 받습니다.

| 필드 | 단위 | 범위 |
|---|---|---|
| `thermal_conductivity` | W/(m·K) | (0, 10⁵] |
| `heat_source_density` | W/m³ | [0, 10¹²], 기본 0 |
| `coefficient`(대류) | W/(m²·K) | (0, 10⁶] |
| `ambient_kelvin`, `kelvin` | K | [1, 2000] |
| `flux` | W/m², 고체 안쪽이 양수 | [−10⁹, 10⁹] |

괄호로 따로 적지 않은 한계는 포함입니다. 형식이 틀린 값은 그 경로에서 `CAD_SCHEMA`, 범위 밖의 수는
버전 4의 길이와 온도처럼 그 경로에서 `CAD_RANGE`입니다.

## 4. 재료와 바디 설정

**재료.** `materials`는 `{"id", "name", "thermal_conductivity"}`의 목록입니다. `name`은 1–80개의
유니코드 코드 포인트이고 공백(유니코드 `White_Space`)만이어서는 안 됩니다. 같은 이름이 있어도 됩니다.
쓰지 않는 재료가 있어도 됩니다.

**바디 설정.** `bodies`는 바디마다 많아야 한 항목, `{"body"}`와 선택 키 `material`,
`heat_source_density`, `mesh_size` 중 적어도 하나를 가진 목록입니다. 항목마다 문서 순서로 검사하고 처음
실패한 것을 알립니다:

1. `body`는 `commands`의 `new` 피처가 만든 바디여야 합니다. 아니면 `/bodies/<i>/body`에서
   `CAD_ID_UNKNOWN`;
2. `boolean`이 소비하지 않았어야 합니다. 아니면 `/bodies/<i>`에서 `CAD_FEATURE_ORDER`, `params`는 버전
   5의 6절처럼 `{"body", "consumed_by"}`;
3. 같은 바디의 두 번째 항목과 `body`만 있는 항목은 그 항목에서 `CAD_SCHEMA`;
4. `material`이 있으면 `materials`의 재료를 가리켜야 합니다. 아니면 `/bodies/<i>/material`에서
   `CAD_ID_UNKNOWN`;
5. 값은 3절대로 검사합니다.

`heat_source_density`는 바디 전체의 고른 체적 열원이고, `mesh_size`는 그 바디의 요소 크기 상한입니다
(8절). 이 검사는 문서만 읽으므로 Studio와 작업기가 똑같이 거부합니다.

항목이 없거나 `material`이 없는 항목의 바디도 모델링, 저장, 메시는 됩니다. 열해석은 `CAD_MATERIAL_MISSING`과
`params.body`로 거부합니다(9절). 이것은 문서 오류가 아닙니다: 문서는 읽히고, 저장되고, 메시됩니다.

## 5. 바디 사이 경계면

한 바디의 면과 다른 바디의 면이 바깥 법선이 서로 반대인 같은 곡면 위에 있고 넓이를 두고 겹치면 두
바디가 **맞닿는다**고 합니다(겹치는 곳이 접촉 영역). 모서리나 점만 공유하거나 선을 따라 닿는 바디는
맞닿지 않습니다. 부피가 겹치는 바디는 메시에서 거부합니다(8절). 맞닿는지는 작업기가 형상으로 정하고
문서에 저장하지 않습니다. 작업기는 모델마다 이를 알려 줍니다(아래 프로토콜 5).

맞닿는 바디 쌍마다 상태가 있습니다:

- **접합**(기본): 접촉 영역으로 열이 지나가고 그 위에서 온도가 이어집니다. 메시는 접촉 영역에서 절점을
  공유합니다.
- **분리**: 접촉 영역으로 열이 지나가지 않고, 양쪽이 거기서 단열입니다. 메시는 두 쪽에 공유하지 않는
  겹친 절점을 둡니다.

`interfaces`는 분리된 쌍을 적습니다: `{"bodies": [<a>, <b>], "state": "separated"}`. `state`의 값은
그것뿐이고, 접합된 쌍은 항목이 없는 것이며 결코 쓰지 않습니다. 각 바디는 4절의 1·2단계처럼 검사합니다.
두 바디는 서로 달라야 하고, 한 쌍은 어느 순서로든 한 번만 나옵니다(아니면 나중 항목에서 `CAD_SCHEMA`).
쓰는 쪽은 두 바디를 그 `new` 피처가 `commands`에 나오는 순서로 쓰고, 읽는 쪽은 어느 순서든 받아 쓰인
대로 둡니다. 피처를 옮기면 그 순서가 바뀔 수 있기 때문입니다. 지금 모델에서 맞닿지 않는 두 바디의 항목은
남겨 두고 효과가 없습니다. 그래서 치수를 바꿔 두 바디가 떨어졌다 다시 붙어도 사용자의 선택이 남습니다.
맞닿지 않는 바디 사이로는 상태와 상관없이 열이 지나가지 않습니다.

**면의 덮인 부분.** 접촉 영역은 바깥 경계가 아닙니다. 면에서 어떤 접촉 영역에도 들지 않은 부분이 그 면의
**드러난 부분**입니다. 열 조건(6절)은 각 면의 드러난 부분에 적용되고, 결과는 그 부분을 지나는 열량을
알려 줍니다. 드러난 부분이 없는 면을 가리키는 열 조건은 메시나 풀이 때 `CAD_CONDITION_INTERFACE`와
`params.face`로 거부하고, 모델은 계속 편집할 수 있습니다. `mesh_size` 조건은 덮인 부분을 포함한 면
전체에 적용됩니다.

**작업기 프로토콜 5.** `--plc`만이 아니라 모든 모델 응답이 다음을 싣습니다:

- `contacts`: 맞닿는 쌍마다 한 항목,
  `{"bodies": [<a>, <b>], "tag": "~<a>|<b>", "area_mm2", "faces": [[<a의 면>, <b의 면>], …]}`. a와 b는
  그 `new` 피처의 순서, `area_mm2`는 면 넓이처럼 정확한 곡면 위에서 적분한 접촉 넓이, `faces`는 그 안에서
  만나는 면 쌍마다 참조나 `?<body>/<n>`으로 적은 것;
- 각 `face_table` 항목에, 면의 일부가 접촉 영역에 들면 `exposed_area_mm2`(없으면 면 전체가 드러남, 0이면
  덮인 면).

작업기가 맞닿은 쌍의 접촉을 계산하지 못하면 보통 응답은 그 쌍을 `"area_mm2": null`, `"faces": []`로
싣습니다. 그 두 바디의 면은 덮임을 알 수 없으므로, 읽는 쪽은 그 면들에 `exposed_area_mm2`가 없어도 전부
드러남으로 읽지 않습니다. `--plc`는 8절대로 `contact`로 거부합니다.

프로토콜 5는 프로토콜 4에 이 키들을 더한 것입니다. Studio는 `contacts`의 맞닿은 쌍과 `interfaces` 항목을
함께 보이고, 보인 쌍에만 상태를 고르게 하며, 덮인 면과 일부 덮인 면을 표시하고, 덮인 면에 열 조건을
적용하려 하면 자기 문구로 거부합니다. 이 버전에서 Studio는 접촉 윤곽을 그리지 않아도 됩니다.

## 6. 조건

조건은 버전 4의 6절처럼 `{"id", "kind", <값 필드>, "faces", "unresolved"}`입니다. 버전 6의 종류는
넷입니다:

| 종류 | 값 필드 | 뜻 |
|---|---|---|
| `fixed_temperature` | `kelvin` | 면의 드러난 부분의 온도 |
| `convection` | `coefficient`, `ambient_kelvin` | 고체 안쪽으로 `coefficient × (ambient_kelvin − T)`의 열유속 |
| `heat_flux` | `flux` | 고체 안쪽으로 고른 열유속(음수면 바깥으로) |
| `mesh_size` | `size` | 그 면의 요소 크기(8절) |

앞의 셋이 **열 조건**이고 `mesh_size`는 다른 범주입니다. 열 조건이 없는 면은 단열입니다. 모르는 종류,
그 종류에 없거나 남는 값 필드는 `CAD_SCHEMA`입니다.

- **겹침.** 한 면은 열 조건 하나와 `mesh_size` 조건 하나에만 들 수 있습니다. 겹침은 `faces`로만
  따지고 `unresolved` 항목은 세지 않습니다. 이를 어긴 문서는 나중에 나온 곳의
  `/conditions/<i>/faces/<j>`에서 `CAD_CONDITION_OVERLAP`, `params` `{"face", "condition", "kind"}`(그
  면, 앞선 조건과 그 종류)로 거부합니다. 이를 어기게 될 편집 작업은 같은 `params`로 거부하고 문서를
  바꾸지 않습니다.
- **선택 하나에 값 하나.** 한 종류의 값을 선택에 적용하는 규칙은 버전 4의 6절을 따르되, "조건"을 "같은
  종류의 조건"으로 읽습니다. 같은 범주의 다른 종류 조건에 든 면이 선택에 있으면
  `CAD_CONDITION_OVERLAP`으로 거부합니다.
- **종류 바꾸기.** Studio는 대신 바꾸기를 제공할 수 있습니다: 고른 면들이 빼기와 똑같이 그 범주의 다른
  종류 조건에서 빠지고(면도 풀리지 않은 항목도 남지 않은 조건은 지움), 새 값을 받습니다. 기록 한
  단계이고, Studio는 면들이 빠져나온 조건을 알려 줍니다.
- **빼기.** 면을 뺄 때는 범주(열 또는 `mesh_size`)를 정합니다. 다른 범주의 조건은 그대로입니다.
- **만나는 고정 온도.** 값이 다른 두 `fixed_temperature` 조건의 드러난 부분이 모서리나 점에서
  만나면(8절의 절점 나누기 뒤) 풀이를 `CAD_CONDITION_CONFLICT`와 `params.faces`(문서 순서로 첫 쌍)로
  거부합니다. 메시 경로는 이것을 검사하지 않습니다: 메시는 조건 값에 달려 있지 않습니다.
- **면 따라가기.** 버전 4의 6절 이전 규칙과 버전 5의 7절 변경 기록은 모든 종류에 똑같이, 한 경로
  `changeRecord → applyChangeRecord`로 적용됩니다.
- **막기.** 어떤 종류든 `unresolved`가 비지 않은 조건은 버전 4의 6절처럼 `CAD_UNRESOLVED`로 메시와
  풀이를 막습니다.
- 조건은 어떤 곡면 종류의 면이든, 어느 바디의 면이든 가리킬 수 있습니다.

## 7. 편집 작업과 실행 취소

버전 5의 9절이 적용됩니다: 사용자 동작 하나가 기록 한 단계이고, 성공한 재생만 기록하며, 실행 취소와 다시
실행은 바이트까지 같은 JSON을 되돌립니다. 버전 6은 다음 작업을 더하고, 각각 기록 한 단계입니다:

- 재료 추가, 이름 바꾸기, 열전도율 바꾸기, 지우기. 바디 항목이 가리키는 재료를 지우면
  `/materials/<i>`에서 `CAD_FEATURE_IN_USE`, `params` `{"material", "dependents"}`(그 재료를 가리키는
  바디들, 문서 순서)로 거부합니다;
- 고른 바디들의 재료, 열원 밀도, 메시 크기 정하기와 지우기. 항목이 없으면 만들고, `body`만 남은 항목은
  지웁니다;
- 바디 쌍의 상태 정하기. 이 작업은 모델의 서로 다른 아무 두 바디나 받습니다. Studio는 작업기가 맞닿았다고
  알린 쌍만 보입니다. 접합으로 정하면 항목을 지웁니다;
- 고른 면들에 어떤 종류의 조건이든 적용, 바꾸기, 빼기(6절).

피처 편집은 같은 기록 단계 안에서 `bodies`와 `interfaces`를 맞춥니다:

- 편집 뒤 바디가 더는 만들어지지 않거나 소비되면(바디를 만드는 `new` 피처를 지우거나 그 `operation`을
  바꾸거나, `boolean`을 더하기·고치기·옮기기·지우기) 그 바디의 항목과 그 바디를 가리키는 경계면을
  지웁니다. 작업은 지운 항목을 문서와 함께 돌려주고, Studio는 기록 단계와 함께 어떤 재료 지정을 지웠는지
  알림(거부가 아님)으로 보입니다;
- `new` 피처의 `body`를 고치면 그 항목과 `interfaces`에서 바디 이름을 바꿉니다;
- 바디가 다시 생기게 하는 편집(불리언에서 도구를 빼거나 불리언을 지움)은 그 항목을 되살리지 않습니다.
  실행 취소는 문서의 나머지와 함께 되살립니다.

## 8. 모든 모델의 메시

**범위.** 재생되는 모든 모델을 메시할 수 있습니다: 바디 하나 또는 여럿, 버전 5의 7절의 모든 곡면 종류의
면, 고리가 몇 개든 있는 면. 모델은 메시 전에, `CAD_UNRESOLVED` 다음으로, `CAD_MESH_UNSUPPORTED`와
`params.reason`으로 거부할 수 있습니다:

- `overlap`: 두 바디의 교집합 부피가 작은 바디 부피의 10⁻⁹보다 큼(`params.bodies`). 사용자는 합치거나,
  빼거나, 옮깁니다. 그보다 작은 교집합은 커널 허용오차로 보아 맞닿음이나 떨어짐으로 셉니다;
- `contact`: 새김이 실패하거나 접촉 조각이 곡면 종류 `other` 위에 있어서 작업기가 접촉 영역을 계산하지
  못함(`params.bodies`);
- `surface`: 작업기가 면의 표본을 뽑지 못함: 표본을 정확한 곡면이나 모서리로 투영하지 못하거나, 투영한
  삼각형이 접히거나, 크기나 허용오차를 맞추면 요소 한도를 넘음(`params.face`, 면의 참조 또는
  `?<body>/<n>` 태그).

여럿이 해당하면 이 순서로 첫 번째를 줍니다. 이 거부는 모델의 오류가 아니므로 모델은 계속 편집하고
저장할 수 있습니다.

**크기.** 바디 b의 점 x에서 목표 요소 크기는

`size(x) = min(h, mesh_size(b), mesh_size 면 f 전체에 대한 min(size_f + d(x, f) / 2))`

입니다. `h`는 실행의 목표 크기(mm), `mesh_size(b)`는 바디의 값(없으면 상한 없음), `size_f`는 면 f의
`mesh_size` 조건의 `size`, `d(x, f)`는 x에서 PLC에 있는 그 면의 facet까지의 거리입니다. 표본을 뽑는 동안 작업기는 대신 정확한
면까지 재고, 둘의 차이는 그 면의 `deviation_mm` 이하입니다. 문서 단위의
크기는 먼저 밀리미터로 바꿉니다. 작업기(표본)와 메시 생성기는 `size(x)`를 똑같이 계산합니다. 메시 전에
바디 부피 위에서 가장 작은 크기보다 성기지 않은 격자로 적분한 예상 사면체 수 `6.3 × ∫ dV / size(x)³`를
요소 한도와 비교하고, 넘으면 `CAD_MESH_LIMIT`으로 거부합니다.

**곡면과 곡선 모서리.** `--plc` 요청은 `h_mm`과, 선택으로 `curve_tolerance_mm`을 싣습니다. 허용오차는
양수이며 `h_mm` 이하여야 합니다. 작업기는 곡선 모서리를 선분으로, 평면이 아닌 면을 꼭짓점이 정확한
모서리나 곡면 위에 있는 삼각형으로 나눕니다:

- 선분이나 삼각형 변은 그 가운데 점의 크기보다 길지 않습니다;
- `curve_tolerance_mm`이 있으면, 잰 현 편차(아래)가 그보다 크지 않습니다;
- 모서리는 한 번만 나누고, 그 모서리를 쓰는 두 면과 그 모서리에서 맞닿는 두 바디가 같은 표본을
  씁니다.

곡면의 삼각형과 곡면 위 접촉 영역의 facet은 **고정**됩니다: 메시 생성기는 그 삼각형과 변에 점을 더하지
않습니다(`meshloom.generate3d`의 `locked_facets`). 그래서 곡면의 모든 경계 절점은 정확한 곡면 위에
있습니다. 평면은 고리를 모두 가진 facet 하나이고 바깥 고리가 먼저입니다. 그 곡선 모서리는 표본을 싣고,
메시 생성기는 거기에 점을 더할 수 있습니다.

허용오차가 없으면 현 편차는 크기만으로 정해져 곡률 반지름 ρ에서 약 `size² / (8ρ)`입니다. 그래서 기하
오차가 P1 오차처럼 크기의 제곱으로 줄고, 메시 수렴 시험은 차수를 유지합니다. 허용오차가 걸리면 굵은
크기에서 편차를 막지만, 그때 기하 오차는 허용오차에 비례해서만 줄어듭니다.

**접촉 영역과 공유 형상.** 맞닿는 쌍마다 작업기는 접촉 윤곽을 두 면의 facet에 새깁니다. PLC에서만 그렇게
하고, 모델의 면, 참조, 면 표는 바뀌지 않습니다. 접촉 영역은 두 바디가 공유하는 facet이 됩니다. 서로 다른
바디의 겹친 꼭짓점과 모서리는 PLC에서 꼭짓점 하나, 표본을 뽑은 모서리 하나입니다.

**PLC 버전 2.** 작업기의 `--plc` 응답은 프로토콜 5의 `bodies`와 `contacts` 옆에 다음을 담습니다:

```json
"plc": {"version": 2, "vertices_mm": [[x, y, z]], "facets": [[[0, 1, 2]]], "tags": ["body3/extrude2/sketch1/start"],
        "locked": [5, 6], "regions": [{"body": "body3", "seed_mm": [x, y, z]}],
        "curved": [{"tag": "body3/hole4/sketch3/wall/p5", "deviation_mm": 0.0012}]}
```

- `facets[i]`는 꼭짓점 번호 고리의 목록이고 바깥 고리가 먼저입니다. `tags[i]`가 그 이름입니다. 면의
  드러난 부분의 facet은 그 면의 참조로, 참조가 없는 면은 `?<body>/<n>`(버전 5의 10절)으로 이름을
  붙입니다. 한 면이 같은 이름의 facet을 여럿 가질 수 있습니다. 접촉 영역의 facet은 `contacts`에 있는 그
  쌍의 이름 `~<a>|<b>`입니다.
- `locked`는 고정된 facet의 번호입니다.
- `regions`는 응답의 `bodies` 순서로 바디마다 엄밀히 안쪽에 있는 점 하나를 줍니다.
- `curved`는 고정된 facet이 있는 이름(곡면과 곡면 위 접촉 영역)마다 `deviation_mm`을 적습니다: 그
  삼각형들의 변 가운데 점과 무게중심에서 잰 정확한 곡면까지의 가장 큰 거리이고, 평면·원통·원뿔·구·원환에서는
  각 삼각형 변의 정확한 현 높이보다 작지 않습니다.

**절점 나누기.** 메시 뒤 각 절점을, 그 절점이 놓인 메시 면을 통해 이어진 사면체 묶음마다 하나씩 복사해
나눕니다. 이때 다른 바디의 두 사면체는 접합된 접촉 영역의 면을 통해서만 이어진 것으로 봅니다. 그래서
모서리나 점만 공유하는 바디와 분리된 접촉 영역의 두 쪽은 절점을 공유하지 않습니다. 9절의 열 묶음은 나눈
메시의 연결 성분입니다.

**메시 뒤 검사.** 메시는 다음일 때만 받아들입니다:

- 모든 사면체의 부피가 양수이고(아니면 `reason` `orientation`) 모든 영역과 이름이 있음(`missing`).
  부동소수점으로 부호를 정할 수 없는 부피(사면체의 가장 큰 모서리 성분의 세제곱의 `10⁻⁹` 이하이거나 유한하지
  않음)는 메시 생성기의 밀리미터 좌표로 정확히 정하므로, 반올림 때문에 양수인 사면체를 거부하지 않음;
- 각 이름의 경계 삼각형 넓이와 PLC에 있는 그 이름의 facet 넓이의 차이가 `10⁻⁶ × A` 이하(`area`;
  메시 생성기를 검사);
- 각 바디 사면체의 부피와 바디의 정확한 부피의 차이가 `10⁻⁶ × V + Σ A_f × d_f` 이하. 바디의 `curved`
  이름마다 정확한 넓이 `A_f`와 `deviation_mm` `d_f`(`volume`; 모델을 검사);
- 얇은 사면체(sliver)가 없음: 바디마다 `min_ratio`, 곧 그 사면체들의 `V / h_loc³` 가운데 가장 작은 값이
  `10⁻¹²` 이상(`sliver`). `V`는 사면체 부피, `h_loc`은 사면체 무게중심에서 위의 크기장 `size(x)`이며 둘 다
  밀리미터라 비율에는 단위가 없습니다. 그보다 작으면 전도 행렬의 조건이 너무 나빠 풀 수 없습니다. 곡면
  메시(접촉과 관)에서 비율 `2.9 × 10⁻¹⁷` 이하는 풀이의 열수지가 0.45~10 % 어긋났고, `4.7 × 10⁻¹¹` 이상은
  반올림 수준의 잔차로 풀렸습니다.

각 이름의 PLC 넓이가 정확한 면과 맞는지는 작업기 자신의 시험이고, 그 편차로 묶입니다. 검사에 실패하면
`CAD_MESH_QUALITY`와 `params` `{"reason", "body", "face"}`(`face`는 `area`일 때만, `sliver`는 `min_ratio`를
더함)로 거부합니다. 이것은 메시를 받아들이는 한계이지 정확도 목표가 아닙니다. 인수 사례는 자기 기준을 따로
정합니다.

**메시 생성기 실패.** 위 검사를 통과한 PLC에서 메시 생성기가 실패하면 `CAD_MESH_QUALITY`,
`params` `{"reason": "mesher", "stage", "body"}`로 거부합니다. `body`는 모델의 바디가 하나일 때만 줍니다(메시
생성기는 어느 영역이 실패했는지 말하지 않습니다). `stage`는 다음 가운데 하나입니다:

| `stage` | 메시 생성기가 하지 못한 일 | 누구의 결함인가 |
|---|---|---|
| `recovery` | 경계 복원(모든 facet을 사면체 안에 넣기) | 이 크기에서의 표본; 다른 `h_mm`이나 `curve_tolerance_mm`이면 될 수 있음 |
| `insertion` | 세분화 중 점 삽입 | `recovery`와 같음 |
| `rounding` | 정확한 결과를 같은 점이나 납작한 사면체 없이 double로 반올림 | `recovery`와 같음 |
| `plc` | PLC 받아들이기(닫혀 있지 않거나 올바른 복합체가 아님) | 우리 쪽: 작업기의 PLC나 어댑터; 알려 주세요 |
| `regions` | 시드로 영역 구별 | 우리 쪽: 어댑터; 알려 주세요 |
| `internal` | 그 밖의 이유로 끝내지 못함 | 우리 쪽; 알려 주세요 |

메시 생성기의 점 상한에 닿는 것은 단계가 아니라 `CAD_MESH_LIMIT`입니다. 메시 생성기 자신의 메시지는 기록에만
남기고 보내지 않습니다.

**메시 키.** 키가 같으면 메시를 다시 씁니다. 키는 버전(커널, 프로토콜, PLC, 어댑터, meshloom), 설정
(`h_mm`, 있으면 `curve_tolerance_mm`, 품질, alpha), PLC, 바디 메시 크기, `mesh_size` 조건과 그 면을
포함합니다. 재료, 열원, 열 조건의 값과 면, 경계면 상태는 포함하지 않습니다. 절점 나누기는 메시 뒤에 하므로
그것만 바꾸면 같은 메시로 다시 풉니다.

## 9. 정상 열해석과 결과

**입력.** 풀이는 문서에서 바디마다 재료와 열원 밀도, 열 조건, 경계면 상태를, 실행에서 `h_mm`과 있으면
`curve_tolerance_mm`을 받습니다. 버전 6 문서의 실행 요청이 열전도율이나 열원 밀도도 실으면 그 요청
필드에서 `CAD_SCHEMA`로 거부해, 문서만이 값의 출처가 되게 합니다. 버전 1–5 문서의 실행은 요청의
열전도율과 열원 밀도를 받아, 문서를 메모리에서 올리고(11절) **실행 재료**를 더합니다: 재료 하나
`{"id": "mat<n>", "name": "Material", "thermal_conductivity": <k>}`(n은 문서의 `next_id`, 그 뒤
`next_id`는 1 늘어남)와, 만들어지고 소비되지 않은 바디마다 그 `new` 피처 순서로 `bodies` 항목
`{"body", "material": "mat<n>"}`, 그리고 0이 아닐 때만 `heat_source_density`. 담은 문서가 올린 문서인 `cad-steady-heat-v3` 기록을 저장합니다.

**거부 순서.** 4–6절의 문서 검사(`CAD_CONDITION_OVERLAP` 포함) 뒤에 열해석 경로는 `CAD_UNRESOLVED`,
`CAD_MESH_UNSUPPORTED`, `CAD_CONDITION_INTERFACE`, `CAD_CONDITION_CONFLICT`, `CAD_MATERIAL_MISSING`,
`CAD_HEAT_ANCHOR`, `CAD_MESH_LIMIT` 순서로 검사한 뒤 메시하고 `CAD_MESH_QUALITY`를 검사한 다음 풉니다.
열수지에서 거부된 풀이는 `reason` `balance`의 `CAD_HEAT`이며, 실행의 마지막 거부입니다. 같은 문서
검사 뒤에 메시 경로는 `CAD_CONDITION_INTERFACE`까지 같게 검사한 뒤 `CAD_MESH_LIMIT`과
`CAD_MESH_QUALITY`를 검사합니다.
`CAD_HEAT_ANCHOR`까지의 검사는 문서와 PLC만 있으면 되므로, 거부될 실행을 위해 메시를 만들지 않습니다.
각 거부는 문서 순서로 첫 문제 항목을 가리킵니다.

**고정점.** 접합된 접촉 영역으로 이어진 바디들이 열 묶음입니다. 묶음마다 `fixed_temperature`나
`convection` 조건이 있는 드러난 면이 적어도 하나 있어야 하고, 없으면 `CAD_HEAT_ANCHOR`와
`params.bodies`(문서 순서의 그 묶음 바디들)로 거부합니다.

**방정식.** 각 바디에서 바디의 열전도율 k와 열원 밀도 q로 `−div(k grad T) = q`. 고정 온도, 대류,
열유속은 그 조건의 면의 드러난 부분에, 나머지는 단열이고 분리된 쌍의 덮인 부분도 단열입니다. 사면체는
버전 4처럼 선형(P1)입니다.

**열량.** 열량은 바디마다 그 바디의 요소 잔차에서 일관된 경계 열유속(질량 행렬로 잔차를 주는 P1 경계 장,
버전 4의 고정 면과 같음)으로 계산합니다. 면의 `outward_w`는 그것을 면의 드러난 삼각형 위에서 적분하고,
접촉 영역의 열량은 바디 a의 것을 그 위에서 적분합니다. 열유속과 대류 면에서는 이것이 준 열유속의 적분과
같습니다. 바디마다 균형이 맞습니다: 그 면들의 `outward_w`와 그 바디에서 나가는 접촉 열량의 합이 풀이기
정밀도 안에서 그 `generated_w`와 같습니다.

**결과 기록.** 실행은 버전 5 기록처럼 `{"result": "cad-steady-heat-v3", "run", "document",
"settings", "mesh_key", "mesh", "versions", "values", "maps", "field", "surface"}`를 저장하고:

- `settings`: `h_mm`, 그리고 있으면 `curve_tolerance_mm`(열전도율은 문서에 있으므로 없음);
- `versions`: 메시 키의 버전들, `galerkin`, `heat_adapter: 3`;
- `values`:
  - `outward_w`: 드러난 부분이 있는 모델의 면 참조마다 한 항목, 단열 면(0 W)도 포함: 그 부분을 지나 고체
    밖으로 나가는 열량. 참조 없는 면은 단열이므로 열량이 0이고 적지 않습니다. 내부 이름은 결코 키가
    아닙니다;
  - `conditions_w`: 열 조건 ID마다 그 면들의 합(`mesh_size` 조건은 적지 않음);
  - `interfaces`: 접촉 이름 `~<a>|<b>`마다 `{"w", "area_mm2", "state"}`: a에서 b로 가는 열량(분리면 0),
    접촉 넓이, `bonded` 또는 `separated`;
  - `bodies`: 바디마다 `generated_w`, `volume_mm3`, `minimum_k`, `maximum_k`;
  - `balance_w`: 모든 `outward_w`의 합에서 모든 `generated_w`의 합을 뺀 값, 풀이기 정밀도까지 0;
- `field.boundary_faces`: 버전 5처럼 면 참조마다 그 드러난 부분 하나씩; 내부 이름(`?…`, `~…`)은 쓰지
  않습니다.

읽는 쪽은 맨 위, `settings`, `values`, `values`의 각 항목에 이 절에 없는 필드가 있는 `-v3` 기록을
거부합니다. `versions`는 정확히 메시 키의 버전들, `galerkin`, `heat_adapter`를 담습니다.

**이력.** 결과는 그것이 담은 문서의 것입니다. 기록의 `document`가 모델 `name`과 모든 재료 `name`을 뺀
뒤 지금 문서와 같고, `settings`가 보이는 실행 설정과 같으면 그 기록은 **현재** 결과입니다. 아니면 이력입니다:
Studio는 그것을 시각과 무엇이 다른지(형상, 메시, 물리)와 함께 이전 실행 아래 보이고, 결코 지금 결과로
보이지 않으며, 다시 계산하면 그 자신의 문서를 씁니다. 모델과 함께 두는 실행 수는 그대로입니다.

## 10. 거부 코드

버전 5의 11절 코드가 적용됩니다. 새로 생기거나 바뀐 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_MESH_UNSUPPORTED` | `params.reason`은 이제 `overlap`, `contact`, `surface`(8절); `bodies`, `curved`, `inner_loop`는 더 주지 않음 |
| `CAD_MESH_QUALITY` | 8절 검사에 실패한 메시; `params` `{reason, body, face}`; `reason` `sliver`는 `min_ratio`(가장 작은 `V / h_loc³`, `10⁻¹²` 미만이면 거부)를 더함; `reason` `mesher`는 `{stage, body}`, `body`는 바디가 하나인 모델만(8절) |
| `CAD_HEAT` | `params.reason` `balance`: 풀이의 열수지가 실패함. `params.error_rel`은 절점 열량 `q_i`(열원, 고정 절점의 반력, 지정 열유속, 대류)에 대한 `|Σ q_i| / Σ |q_i|`로, 백분율이 아닌 비율(유한하지 않으면 `null`); `10⁻¹⁰`을 넘으면 거부. `params`가 없으면 전과 같음 |
| `CAD_MESH_LIMIT` | 이제 8절의 크기 분포 예상 |
| `CAD_MATERIAL_MISSING` | 재료가 없는 바디가 있는 모델의 열해석; `params.body` |
| `CAD_CONDITION_INTERFACE` | 드러난 부분이 없는 면의 열 조건; `params.face` |
| `CAD_CONDITION_CONFLICT` | 값이 다른 두 고정 온도의 드러난 부분이 만남; `params.faces` |
| `CAD_HEAT_ANCHOR` | 고정점 없는 열 묶음 `params.bodies`가 더해짐 |
| `CAD_CONDITION_OVERLAP` | 한 면의 열 조건 둘이나 `mesh_size` 조건 둘에도; `params` `{face, condition, kind}` |
| `CAD_FEATURE_IN_USE` | 쓰이는 재료 지우기에도; `params` `{material, dependents}` |

코드를 더하는 변경은 두 언어의 이 표에 그 코드를 더합니다.

## 11. 호환

- **읽기.** 읽는 쪽은 버전 1–6을 받습니다. 버전 5 파일은 먼저 버전 5 문법으로 검사하고(버전 6이 더하는
  키는 `CAD_SCHEMA`), 올린 뒤, 버전 6으로 검사합니다. 버전 1–4는 먼저 버전 5의 12절처럼 버전 5로
  올립니다. 올리기는 `version`을 6으로 하고 `materials`, `bodies`, `interfaces`를 `[]`로 `commands` 뒤,
  `conditions` 앞에 넣습니다. 명령, 참조, 조건, ID, `next_id`는 그대로입니다.
- **저장**은 버전 6을 씁니다. 올린 파일은 원래 파일과 같은 측정값, 참조, 조건으로 재생됩니다. 메시는 되고,
  바디에 재료를 주면 풀립니다.
- **이전 Studio**는 버전 5까지 읽고 버전 6은 `CAD_VERSION_NEWER`로 거부합니다.
- **저장된 결과**의 종류 `cad-steady-heat-v1`과 `-v2`는 담은 문서와 설정을 그대로 둡니다. 다시 계산하면
  문서를 메모리에서 올리고, 저장된 `conductivity`와 저장된 열원 밀도로 9절의 실행 재료를 더하므로,
  다시 계산한 값이 맞습니다.

## 12. 누가 무엇을 바꾸는가

| 갈래 | 맡는 파일 | 내놓는 것 |
|---|---|---|
| A — 스키마와 편집 | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, `workspace-cad-features.mjs`, `workspace-cad-boundaries.mjs`, 새 `workspace-cad-physics.mjs`, `tools/studio_cad/document.rs`, `cad_replay.py`의 `check_document`와 `conditions`, `workspace-cad-heat-record.mjs` | 버전 6 읽기·검사·저장; 버전 5에서 올리기; 문서에서의 2–7절: 재료, 바디 항목, 경계면, 조건 종류, 겹침, 7절의 작업과 그 거부·돌려주는 지운 항목; `-v3` 기록 읽기 |
| B — 작업기 | 새 `tools/studio_cad/plc.rs`, `features.rs`의 `for_mesh` 갈래와 응답, `faces.rs`의 `mesh_reason`, `cad_replay.py`의 PLC 버전 검사 | 프로토콜 5 `contacts`와 `exposed_area_mm2`; `--plc` 버전 2: 곡선 모서리와 곡면의 표본, 구멍 난 facet, 씨앗점이 있는 여러 바디, 접촉 영역과 그 새김, 공유 꼭짓점과 모서리, `curved` 편차; `overlap`·`contact`·`surface` 거부 |
| C — 메시와 풀이 | `cad_mesh.py`, `cad_heat.py`, 그리고 이들이 쓰는 `thermal3d.py`의 공용 도우미 | 크기 분포와 고정 facet을 쓰는 다중 영역 메시; 크기 분포의 `CAD_MESH_LIMIT`; 절점 나누기; 검사와 `CAD_MESH_QUALITY`; 재료, 열원, 대류, 열유속; `CAD_CONDITION_CONFLICT`; 고정점; 열량; `-v3` 기록과 메시 키; 버전 1–5 문서의 실행과 v1·v2 기록 다시 계산 |
| D — Studio | `workspace-cad-panel.mjs`, `workspace-cad-heat.mjs`, `workspace-cad-mesh.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, `workspace-model3d-view.mjs`의 CAD 연결, 새 `workspace-cad-materials.mjs` | 패널 상태인 바디 고르기와 재료·바디 설정; 알린 쌍의 경계면 상태; 덮인 면; 면의 조건 종류, 바꾸기, 메시 크기; 면·조건·경계면·바디별 결과; 현재 결과와 이전 결과; 새 거부와 알림의 영어·한국어 문구. A의 작업은 3단계 피처 트리처럼 `ops`로 주입 |

9절의 실행 재료는 열해석 경로(C)에서만 만듭니다. A는 그것을 기준 함수 `workspace-cad-physics.mjs`의
`assignRunMaterial`로 주고, C의 Python은 같은 바이트를 씁니다. 인수 사례가 그것을 고정합니다.

`workspace-cad-changes.mjs`, `workspace-cad-history.mjs`, `workspace-cad-selection.mjs`는 버전 5의 동작을
유지합니다. 그중 하나를 바꿔야 하는 갈래는 이 문서를 통해 맞춥니다. B와 C는 이 문서가 정한 PLC 버전 2에서
만납니다. C는 시험용 PLC를 스스로 만들어, D는 프로토콜 5 고정 자료로 먼저 시작할 수 있습니다. 인수 사례와
독립 기대값은 네 갈래와 따로 등록합니다. 이 문서가 버전 5의 기대를 바꾸는 시험과 문서(버전 5의 10절 메시
범위, 열해석 경로의 거부 순서)는 그 변경을 착지시키는 갈래가, 이유와 4단계 사례를 적은 따로 된 커밋으로
고칩니다.

## 13. 구현 메모

위 규칙을 구현이 어떻게 읽는지 적는 메모는 구현 갈래가 여기에 더합니다.

- **접촉 영역(프로토콜 5).** 정확한 상자가 닿는 바디 쌍마다 작업기는 먼저 두 바디를 교차합니다. 교집합의
  부피가 작은 바디 부피의 10⁻⁹보다 크면 겹침이고, 그 쌍은 `contacts`에 싣지 않습니다. 그렇지 않으면 SMLib이
  각 바디를 다른 바디로 새겨 다른 바디가 닿는 곳에서 각 면을 자르고, 안쪽 점이 바깥 법선이 반대인 채로 다른
  바디의 경계 위에 있는 조각이 접촉 영역에 속합니다. `area_mm2`는 첫 바디 쪽 조각들의 정확한 넓이의
  합입니다. 두 면이 완전히 겹치면 새김이 아무것도 자르지 않아 바디를 돌려주지 않으므로, 작업기는 원래
  바디의 면을 분류합니다. 면의 `exposed_area_mm2`는 정확한 넓이에서 그 조각들의 넓이를 뺀 값이고, 그
  차이가 면 넓이의 10⁻⁹ 이내이면 0입니다.
- **읽기와 쓰기(A 갈래).** `workspace-cad-schema.mjs`(Studio)와 `tools/studio_cad/document.rs`(작업기)는
  같은 검사와 같은 올리기를 하고, 문서 오류마다 같은 코드, 포인터, `params`를 줍니다
  (`tests/simcase/studio_cad_schema.cjs`). 버전 5 파일은 먼저 버전 5 문법으로, 쓰인 그대로의 파일을
  가리키는 포인터로 검사한 뒤 올려서 버전 6으로 검사합니다. 버전 1–4는 전처럼 먼저 버전 5로 올립니다.
- **검사 순서.** 먼저 키와 형식을 문서 전체에 걸쳐 키 순서대로(작업면, 명령, 재료, 바디 항목, 경계면,
  조건) 검사합니다. 조건의 값 필드가 빠지거나 남으면 그 종류 다음에 알리므로, 모르는 종류는 그
  `kind`에서 `CAD_SCHEMA`입니다. 다음으로 하나의 이름 공간에서 식별자를 명령, 작업면, 재료, 조건
  순서로 검사합니다. 그다음 명령을 버전 5 14절대로, 이어서 재료마다 열전도율, 4절의 단계대로 바디 항목,
  경계면(바디마다 차례로 4절의 1·2단계, 그다음 같은 바디 두 번이나 되풀이된 쌍은
  `/interfaces/<i>`에서 `CAD_SCHEMA`), 마지막으로 조건을 문서 순서대로 각각 값, 그다음 면을 검사합니다.
  처음 실패한 것을 알립니다.
- **재료 이름.** 이름은 코드 포인트로 세고, 모든 문자가 유니코드 `White_Space` 속성을 가지면
  거부합니다(Studio는 `\p{White_Space}`, 작업기는 `char::is_whitespace`).
- **작업기.** 작업기는 버전 6의 모든 키를 읽습니다. `prescribed_temperature`와 면 표의 `kelvin`은
  `fixed_temperature` 조건에서만 옵니다. 다른 종류는 메시와 풀이가 읽습니다. 어느 종류든 조건의 면은
  모두 모델의 면으로 풀려야 하며, 아니면 고정 온도처럼 `CAD_REF_UNRESOLVED`입니다. 다른 종류의 면은
  모델을 만든 뒤 검사하므로, 메시 요청에서는 메시 가능 범위의 거부가 먼저 옵니다. 어느 종류든 해결되지
  않은 항목은 메시 생성을 막습니다(`CAD_UNRESOLVED`). `cad_replay.conditions`는 고정 온도의 면만 주고,
  어느 종류든 해결되지 않은 항목을 알립니다.
- **올리기 요청.** `openphysics-cad-worker --upgrade`는 표준 입력에서 버전 1–6 문서를 읽어, 검사한
  버전 6 문서를 담은 `{"ok": true, "protocol", "kernel_commit", "document"}`이나 재생과 같은 거부로
  답합니다. 문서의 키는 모든 개체에서 1절과 버전 5의 쓰기 순서로 쓰므로, 답은 Studio의
  `readCadDocument`와 키마다 값마다 같습니다(`tests/simcase/test_studio_cad_upgrade.py`, 버전 4·5
  파일은 독립 오라클과도 비교). `cad_replay.upgrade(doc)`가 이를 실행해 `{ok: true, document}`를
  돌려주고, 열해석 경로는 그 문서를 기록에 담습니다.
- **저장된 결과.** `cad-steady-heat-v1`이나 `-v2` 기록은 그 기록이 쓰인 버전 2–5의 문서를 담을 때만
  받습니다. 버전 6 문서는 `-v3` 기록만 담습니다.
- **`-v3` 기록 읽기.** `workspace-cad-heat-record.mjs`는 열해석 경로가 쓰는 필드를 읽습니다.
  `versions`는 정확히 `cad_kernel`, `cad_protocol`, `plc`(PLC 버전), `adapter`, `meshloom`,
  `meshloom_kernel`, `galerkin`, 그리고 3인 `heat_adapter`입니다. `mesh`는 메시 통계를 담고 절점과
  사면체 개수만 검사합니다. 담긴 문서는 해결되지 않은 항목이 없고 모든 바디에 재료가 있는 올바른 버전 6
  문서입니다. `outward_w`의 키는 문서의 면 참조이고 열 조건의 모든 면이 그 안에 있습니다.
  `conditions_w`는 정확히 열 조건들이고, 각각 그 면들의 열량 합과 크기 합의 10⁻⁹ 안에서 같습니다.
  `interfaces`의 키는 모델의 두 바디를 `new` 피처 순서로 적은 접촉 태그이고, 문서의 `interfaces`가 그
  쌍을 가질 때에만 `separated`이며 그때 열량은 0입니다. `bodies`는 정확히 모델의 바디들이고, 열원이 없는
  바디의 `generated_w`는 0입니다. `balance_w`는 두 합의 차이로, 항들의 10⁻⁹ 안에서 같습니다. 맵이 있으면
  `field.region_names`는 `new` 피처 순서의 바디들이고, 필드의 절점 수는 `nodes_m`에서 정해지며(절점
  나누기 뒤라 메시의 수보다 클 수 있음), `field.boundary_faces`의 키는 정확히 `outward_w`의 키이고, 표면의
  각 면은 한 바디 위에 있습니다. 맵이 없는 기록에는 `field`도 `surface`도 없습니다.
- **편집 연산(A 갈래).** `workspace-cad-physics.mjs`에 7절의 연산이 있습니다. `addMaterial`,
  `renameMaterial`, `setMaterialConductivity`, `deleteMaterial`, `setBodySettings`(`null`로 둔 필드는
  지우고, 기본값과 같은 값은 쓰지 않으며, 새 항목은 기존 항목 뒤에 바디의 `new` 피처 순서로 붙음),
  `setInterfaceState`, 그리고 조건에 대해 `applyCondition`, `replaceCondition`,
  `removeConditionFaces`(범주별), `resolveConditionItem`입니다. 마지막 것은 버전 5의 `resolveItem`과
  달리 조건의 범주 안에서만 겹침을 검사합니다. 아무것도 바꾸지 않는 연산은 입력을 그대로 돌려줍니다.
  읽기가 주는 거부는 결과 문서를 가리킵니다. 연산의 겹침 거부는 경로가 `''`이고 6절의 `params`를
  가지며, 그 면을 가진 조건을 알립니다.
- **연산이 돌려주는 것.** `workspace-cad-features.mjs`의 피처 연산은 버전 5처럼 문서를 돌려줍니다.
  피처 편집은 없어진 바디의 항목과 경계면을 지우고, 이름이 바뀐 바디의 것은 이름을 바꿉니다. 지운
  것과, 바꾸기에서 면이 빠져나간 조건은 `cadOperationNotice(doc)`가 문서와 함께
  `{bodies, interfaces}`나 `{left}`로, 없으면 null로 돌려줍니다.
- **실행 재료.** `assignRunMaterial(doc, conductivity, heatSourceDensity)`가 9절의 기준입니다. 버전
  1–5 문서를 받고, 버전 6은 `CAD_VERSION`으로 거부합니다.
**트랙 C(메시와 풀이: `cad_mesh.py`, `cad_heat.py`).**

- 크기 분포의 거리 `d(x, f)`는 면의 참조로 이름 붙은 facet까지와, `faces`에 그 면이 들어 있는 모든 접촉의
  접촉 facet까지의 거리입니다. 그래서 8절 말대로 덮인 부분도 셉니다.
- 예상 사면체 수는 `mesh_size` 면이 없으면 정확합니다. 정확한 부피로 6.3 Σ V_b / s_b³입니다. 그런 면이 있으면
  1/size³가 1/s_b³를 넘는 부분을, 면이 크기를 줄이는 곳에서만 팔분 트리로 적분합니다. 셀은 그 안에서 분포가
  가질 수 있는 가장 작은 크기(분포는 거리의 절반까지만 바뀜) 이하가 될 때까지 나눕니다. 잎마다 2 × 2 × 2
  가우스 점을 쓰고, 중심을 담은 바디(일반화된 감김수)에 셉니다. 기울어진 크기의 상자에서 닫힌 식과 0.25 %
  안으로 맞습니다.
- 메시는 절점 나누기 전에 저장합니다. 나누기와 열해석은 실행의 경계면 상태를 읽습니다. 분리된 접촉의 두 자국은
  `~<a>|<b>@<body>` 꼴의 내부 태그를 단 단열면이며, 기록에는 쓰지 않습니다.
- `CAD_CONDITION_CONFLICT`는 메시 전에 PLC에서 정합니다. 두 고정 면은 한 절점으로 남는 PLC 꼭짓점을 공유할 때
  만납니다. 같은 바디의 면이거나, 그 꼭짓점에서 접합된 접촉 facet으로(전이적으로) 이어진 바디들의 면입니다.
- 열량은 바디마다 그 요소 잔차, `K T − F`에서 그 바디의 열유속·대류 하중을 뺀 값에서 구합니다. 이때 galerkin과
  같은 P1 적분을 씁니다. 바디의 고정 면과 접합된 접촉 쪽에 대한 일관 경계 열유속이 고정 면과 접촉의 값을
  줍니다. 열유속·대류 면은 준 열유속의 적분을, 단열 면은 0을 알립니다. `bodies[].volume_mm3`는 푼 사면체의
  부피이며, `generated_w`가 쓰는 부피입니다.
- `CAD_CONDITION_OVERLAP`은 열해석 경로도 스스로 확인합니다. `params`는 `{face, condition, kind}`이며,
  `CAD_UNRESOLVED` 앞에서 확인합니다.
- 버전 5 문서의 실행은 Python에서 버전 6으로 올립니다. 버전 1–4는 작업기의 올리기(`cad_replay.upgrade`,
  트랙 A)를 써서 Studio와 같은 바이트가 됩니다. 그것이 없으면 그런 실행은 `CAD_WORKER`로 거부합니다.
