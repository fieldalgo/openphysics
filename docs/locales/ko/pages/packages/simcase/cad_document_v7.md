# CAD 문서 버전 7: STEP 가져오기와 내보내기, 필렛, 모따기, 면 편집

[English](../../../../../packages/simcase/cad_document_v7.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 6](cad_document_v6.md)

**상태: 계획된 계약(초안).** 이 문서는 Studio CAD 5단계의 첫 부분(5a), 곧 STEP 읽기·쓰기와 가져오거나
만든 모든 바디의 첫 편집의 계약입니다. Studio와 CAD 작업기는 아직 버전 7을 읽거나 쓰지 않습니다.
12절의 갈래가 구현하고, 인수 사례는 갈래와 따로 등록합니다. 나중에 계약을 고칠 수 있습니다. 고치는
변경은 이 문서와 영어 문서, 영향을 받는 시험을 함께 고칩니다.

버전 7은 [버전 6](cad_document_v6.md)을 넓힙니다. 버전 6의 재료, 바디 항목, 경계면, 조건, 메시와
열해석, 그리고 버전 6을 거쳐 버전 5의 스케치, 피처, 면 출처, 참조, 변경 기록과 편집 작업, 버전 4의
식별자, 단위, 이전 규칙과 실행 취소 규칙을 그대로 둡니다. 이 문서가 다시 적지 않은 규칙은 버전 6의 해당
절이 그대로 적용됩니다. 버전 7이 더하는 것:

- 문서 안에 넣어 두는 STEP 파일, 그리고 그 파일의 솔리드 하나로 바디 하나를 만드는 `import` 피처.
  면은 STEP 면 개체로 참조합니다;
- 모델의 바디를 STEP 파일(AP242)로 내보내기, 문서 밖에서;
- 모서리 참조, 그리고 반지름·거리가 일정한 `fillet`·`chamfer` 피처;
- 가져오거나 만든 모든 바디의 첫 직접 면 편집인 `offset_faces`·`delete_faces` 피처;
- 가져오기 진단과 복구, 그리고 파일이나 편집이 할 수 없는 일을 이름으로 알려 주는 거부;
- 어떤 평면 위의 평면 면이든 메시(버전 6은 축에 수직이 아닌 평면 대부분을 거부함).

셸, 스윕, 로프트, 패턴, 구배, 가져온 파일 교체, 조립 구속, 과도 열, 줄 발열, 구조는 이 버전에 없습니다.

STEP 읽기·쓰기는 작업기가 고정한 커널(SolidCraft v0.55.0, `021f71592a29056834e713a49926b41980b15825`의
SolidCore `solidcore-step`)의 것으로, 공개 표준에서 직접 작성했고 허용형 라이선스입니다. SolidCore는 API가
실험 단계라고 밝힙니다. 커널이 더 읽더라도 이 버전이 지원하는 범위는 4절입니다.

## 1. 문서

```json
{
  "format": "openphysics-cad",
  "version": 7,
  "name": "Bracket",
  "unit": "mm",
  "next_id": 9,
  "files": [
    {"id": "file1", "name": "bracket.step", "sha256": "…", "bytes": 48211, "text": "ISO-10303-21;\n…"}
  ],
  "workplanes": [],
  "commands": [
    {"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 187, "occurrence": []},
    {"op": "fillet", "id": "fillet4", "body": "body3", "radius": 2,
     "edges": [{"id": "e5", "faces": ["body3/import2/face/31", "body3/import2/face/58"]}]},
    {"op": "offset_faces", "id": "offset6", "body": "body3", "distance": 1.5,
     "faces": ["body3/import2/face/102"]}
  ],
  "materials": [{"id": "mat7", "name": "Aluminium", "thermal_conductivity": 167}],
  "bodies": [{"body": "body3", "material": "mat7"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc8", "kind": "fixed_temperature", "kelvin": 350,
     "faces": ["body3/fillet4/round/e5"], "unresolved": []}
  ]
}
```

`files`는 필수이고 `next_id` 뒤, `workplanes` 앞에 쓰며 비었으면 `[]`입니다. 키는 보인 순서로 씁니다.
읽는 쪽은 버전 6처럼 모든 단계에서 모르는 키와 지원보다 새 `version`(`CAD_VERSION_NEWER`)을 거부합니다.
저장은 바이트 단위로 안정적입니다. 파일의 `text`는 읽은 그대로 다시 씁니다.

## 2. 식별자

버전 6 2절이 적용됩니다. 파일은 접두사 `file`, 피처는 `import`, `fillet`, `chamfer`, `offset`
(`offset_faces`), `delete`(`delete_faces`)를 씁니다. 필렛·모따기의 모서리 항목은 접두사 `e`를 씁니다.
모두 `next_id`에서 ID를 받습니다.

## 3. 파일

파일 항목은 `{"id", "name", "sha256", "bytes", "text"}`입니다.

- `text`는 읽은 STEP 파일 전체를 담은 문자열입니다. 파일은 올바른 UTF-8이어야 합니다(STEP Part 21은
  7비트 문자로 쓰므로 표준을 따르는 파일은 모두 그렇습니다). 아니면 추가할 때 `CAD_IMPORT` `encoding`으로
  거부합니다.
- `bytes`는 `text`의 UTF-8 길이이고 최대 20 971 520(20 MiB)입니다. 더 큰 파일은 추가할 때 `CAD_IMPORT`
  `size`로 거부하며 `params`는 `{"bytes", "limit"}`입니다.
- `sha256`은 그 인코딩의 SHA-256(소문자 16진수)입니다. `sha256`이나 `bytes`가 `text`와 맞지 않는 문서는
  읽을 때 `/files/<i>`에서 `CAD_IMPORT` `hash`로 거부하므로, 손으로 고친 텍스트가 조용히 통과하지 않습니다.
- `name`은 사용자가 고른 파일 이름으로 표시에만 씁니다(1–255자).

파일은 고치지 않습니다. 가져온 형상을 바꾸는 일은 모두 피처입니다. 어떤 `import`도 가리키지 않는 파일은
그런 피처가 마지막으로 지워지는 같은 기록 항목에서 지웁니다(파일 추가와 그 파일에서 가져오기도 한
항목입니다). 문서 단위는 파일에 적용되지 않습니다. STEP은 자기 길이 단위를 가집니다(4절).

## 4. 가져오기 피처와 STEP 지원 범위

`{"op": "import", "id", "file", "body", "item", "occurrence"}`는 파일의 솔리드 하나로 새 바디 `body`를
만듭니다. `item`은 솔리드(`MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`, 또는 읽는 쪽이 `FACETED_BREP`나 닫힌
`SHELL_BASED_SURFACE_MODEL`로 만든 솔리드)의 STEP 개체 번호로, 작업기가 그 솔리드에 알려 주는
`source_item`입니다. `occurrence`는 루트 제품에서 솔리드를 가진 부품까지의 조립 인스턴스 이름 목록이며,
조립이 없는 부품이면 비어 있습니다. 부품이 여러 번 나올 때 배치 하나를 고릅니다. 바디는 그 경로를 따른
파일의 배치로 놓입니다. 가져오기는 `new` 피처입니다. `operation` 필드가 없고, 바디가 그 전에 있어서는
안 됩니다.

**지원 범위.** 버전 7은 커널이 읽는 AP203, AP214, AP242(1–4판)를 지원합니다. 평면, 원통, 원뿔, 구,
토러스 곡면, B-spline과 유리 B-spline 곡면, 회전면과 직선 압출면, 트림면과 오프셋면, 직선, 원뿔곡선,
B-spline 곡선; SI 접두사가 붙은 미터 길이 단위와 변환 단위(인치); 배치(`AXIS2_PLACEMENT_3D`)와 조립
인스턴스(`NEXT_ASSEMBLY_USAGE_OCCURRENCE`와 `ITEM_DEFINED_TRANSFORMATION` 또는 매핑 항목). 좌표는 파일의
단위로 밀리미터가 되므로 바디는 문서 단위와 상관없이 같은 값으로 측정됩니다. 지원하지 않는 것: 매개변수
공간 곡선으로만 주어진 모서리, 커널이 인증하지 못하는 스플라인 오프셋, 대칭·배율 변환, 입력으로서의 검증
속성(아래 진단에만 읽습니다).

**가져오기 추가.** Studio는 파일을 작업기의 `--step-list` 요청(10절)으로 보내고, 작업기는 파일의
솔리드마다 `item`, `occurrence`, `name`, `closed`, `faces`, 배치된 솔리드의 측정값(부피, 넓이, mm 단위
외곽 상자), 있으면 파일의 검증 속성, 그리고 파일의 스키마·작성 시스템·읽기 경고를 돌려줍니다. 사용자가
솔리드를 하나 이상 고르면 각각이 `import` 명령 하나가 되어, 목록 순서대로 기록 항목 하나에 들어갑니다.

**거부.** 닫히고 올바른 솔리드를 만들 수 없는 가져오기는 `/commands/<i>`에서 `CAD_IMPORT`로 거부하며
`params.reason`은 다음과 같습니다.

| 이유 | 언제 | 추가 `params` |
|---|---|---|
| `read` | 읽는 쪽이 파일을 거부함(문법, 지원하지 않는 스키마 구성, 읽기 한도) | `message` |
| `empty` | 파일에 솔리드가 없음 | |
| `item` | `item`과 `occurrence`가 파일의 어떤 솔리드도 가리키지 않음 | `item`, `occurrence` |
| `open` | 솔리드가 닫히지 않음: 읽는 쪽이 면을 빼놓음 | `left_out`(STEP 면 번호), `message` |
| `invalid` | 솔리드가 커널의 유효성 검사를 통과하지 못하고 복구(아래)로도 올바르게 되지 않음 | `checks`(실패한 검사 이름) |
| `encoding`, `size`, `hash` | 3절 | |

**복구.** 읽은 솔리드가 유효성 검사를 통과하지 못하면 작업기가 커널의 `repair`를 기본 설정으로 한 번
돌립니다. 복구된 솔리드가 올바르면 받아들이고, 응답에 복구가 한 일(`repaired`)을 적으며 Studio는 가져오기와
함께 보여 줍니다. 복구는 재생의 일부이므로 같은 파일은 재생마다, 그리고 고정된 작업기를 쓰는 모든
컴퓨터에서 같은 바디를 줍니다.

## 5. 가져오거나 편집한 바디의 면 참조

버전 5 7절의 문법을 넓힙니다.

| 피처 | 참조 | 출처(작업기 프로토콜 6) |
|---|---|---|
| import | `<body>/<import>/face/<n>`, n은 면(`ADVANCED_FACE` 또는 `FACE_SURFACE`)의 STEP 개체 번호 | `<import>/face/<n>` |
| fillet | `<body>/<fillet>/round/<모서리 ID>` | `<fillet>/round/<모서리 ID>` |
| chamfer | `<body>/<chamfer>/bevel/<모서리 ID>` | `<chamfer>/bevel/<모서리 ID>` |

`offset_faces`와 `delete_faces`는 자기 면을 만들지 않습니다. 그다음은 버전 5 규칙이 그대로 적용됩니다.
면은 커널의 정확한 면 이력으로 뒤 피처를 지나도 출처를 유지하고, 연산이 새로 만든 면(세 라운드가 만나는
모서리의 블렌드 등)은 출처가 없으며, 면은 출처가 정확히 하나이고 다른 면이 그 출처를 갖지 않을 때만
참조를 가집니다. **그래서 STEP 면 하나의 이음 조각은 모호합니다.** 커널은 닫힌 STEP 면(완전한 원통)을
같은 개체 번호를 공유하는 조각으로 자를 수 있고, 그 조각은 버전 5에서 나뉜 면의 조각처럼
`unresolved_sources`에 오르며 조건을 받을 수 없습니다. 필렛, 모따기, 면 편집에 커널이 정확한 이력을
알려 주지 않으면 작업기는 버전 5처럼 그 피처를 `CAD_WORKER` `history`로 거부합니다.

## 6. 모서리 참조

필렛이나 모따기는 모서리를 커널 번호나 점이 아니라 그곳에서 만나는 면으로 부릅니다. 모서리 항목은
`{"id", "faces": [<면 참조>, <면 참조>]}`이고, 서로 다른 두 참조를 피처의 문서 순서대로(같으면 문자열
순서로) 적습니다. 모서리는 **두 면이 공유하는 모서리**이며, 그 피처 앞의 명령이 만든 모델에서 찾습니다.

- 그곳에서 풀리지 않는 면 참조는 버전 5에서 작업면의 `on_face`처럼
  `/commands/<i>/edges/<j>/faces/<k>`에서 `CAD_REF_UNRESOLVED`로 거부합니다;
- 공유하는 모서리가 없거나 여럿인 두 면은 `/commands/<i>/edges/<j>`에서 `CAD_EDGE`로 거부하며
  `params.reason`은 `none` 또는 `several`(`params.count`)입니다. 여러 모서리로 만나는 면은 다른 쌍을
  골라 필렛하거나 뒤 버전에서 다룹니다;
- 모서리는 피처의 `body` 위에 있어야 합니다(`CAD_EDGE` `body`).

바디 이름을 바꾸는 편집은 조건, 경계면, 작업면처럼 같은 기록 항목에서 모서리 참조의 `<body>` 부분도
고칩니다. 편집 뒤 모서리 참조가 더 이상 풀리지 않으면 그 편집을 거부하고 마지막 유효 모델을 둡니다(버전
5 9절). 사용자는 먼저 필렛을 고치거나 지웁니다. 필렛·모따기는 모서리 면의 피처를 참조하므로, 필렛이 남아
있는 동안 그 피처를 지우면 `CAD_FEATURE_IN_USE`입니다.

## 7. 필렛, 모따기, 면 편집 피처

| 명령 | 필드 | 효과 |
|---|---|---|
| `fillet` | `body`, `radius`, `edges` | 각 모서리를 일정한 `radius`(길이, 10⁻³–10³ mm)로 둥글게 함. 모든 모서리를 커널 호출 한 번에 넣으므로 한 꼭짓점에서 만나는 라운드는 그곳에서 블렌드됨 |
| `chamfer` | `body`, `distance`, `edges` | 각 모서리를 두 면에 같은 `distance`(길이, 10⁻³–10³ mm)로 깎음 |
| `offset_faces` | `body`, `distance`, `faces` | 각 면을 바깥 법선을 따라 `distance`(부호 있는 길이, 0 아님, `|distance|` 10⁻³–10³ mm; 음수는 재료 안으로)만큼 옮기고, 이웃 면이 늘거나 잘려 만나게 함 |
| `delete_faces` | `body`, `faces` | 면을 지우고 이웃 면을 늘려 틈을 닫음(예: 구멍의 벽과 바닥을 지우면 구멍이 메워짐) |

`edges`와 `faces`는 항목이 하나 이상이고 같은 항목이 두 번 없습니다(`CAD_SCHEMA`). 각 피처는 그 `body`를
바꾸며, 그 바디가 있어야 합니다. 커널 결과는 연결된 닫힌 솔리드 하나여야 합니다. 거부는
`/commands/<i>`에서 `params.reason`과 함께 줍니다.

| 코드 | 이유 | 언제 |
|---|---|---|
| `CAD_FILLET` | `too_large` | 반지름이 모서리 둘레 면에 맞지 않음. `params.max_mm`은 커널이 찾은 되는 가장 큰 반지름, 또는 `null` |
| `CAD_FILLET`, `CAD_CHAMFER` | `kernel` | 커널이 블렌드를 거부함. `params.message` |
| `CAD_FACE_EDIT` | `kernel` | 커널이 면을 옮기거나 지우지 못함. `params.message` |
| 셋 모두 | `empty`, `disconnected` | 버전 5 불리언처럼 결과가 비었거나 조각으로 나뉨 |

**변경 기록.** 버전 5 7절이 적용됩니다. 필렛은 각 모서리의 두 면을 유지하므로(`Modified`) 그 조건이
남습니다. 라운드는 새 참조를 가진 새 면이고 조건이 없습니다. 오프셋이나 삭제는 옮기거나 늘린 면을 출처와
함께 유지합니다. `delete_faces`가 지운 면은 후속이 없으므로, 그 면의 조건은 이유 `deleted`로
`unresolved`가 되고(규칙 2) 사용자가 다시 고릅니다. 아무것도 조용히 이웃 면으로 옮기지 않습니다.

**면 끌기.** 가져온 바디의 면, 또는 버전 5 끌기가 정의되지 않은 면을 끌면 놓을 때 그 면의
`offset_faces` 피처를 만듭니다(마지막 피처가 그 면 하나만의 `offset_faces`이면 그 `distance`를 고칩니다).
기록 항목 하나입니다. 버전 5 끌기는 그대로입니다.

## 8. 메시

버전 6 8절이 가져오거나 만든 모든 바디에 적용되며, 두 가지가 바뀝니다.

- **어떤 평면 위의 평면 면.** 점들이 실수(double)에서 정확히 같은 평면에 있지 않은 평면 면을 더 이상
  `CAD_MESH_UNSUPPORTED` `surface`로 거부하지 않습니다. 작업기는 곡면처럼 그 면을 정확한 평면 위의 잠긴
  삼각형으로 표본하므로 메셔가 점을 더하지 않습니다. 그 `deviation_mm`은 곡면과 함께 알립니다. 점들이
  정확히 같은 평면에 있는 평면 면은 버전 6처럼 facet 하나로 둡니다.
- **`other` 종류의 곡면.** B-spline, 회전, 압출, 트림, 오프셋 곡면 위의 면은, 버전 6이 이미 `other`에
  하듯 커널로 정확한 곡면에 투영해 표본합니다. 작업기가 표본할 수 없는 면은 그대로 `CAD_MESH_UNSUPPORTED`
  `surface`입니다.

버전 6 8절의 메시 키는 형식이 그대로입니다. PLC를 해시하므로 형상 편집마다 바뀌고, 가져온 바디의 키는
고정된 작업기를 쓰는 모든 컴퓨터에서 같습니다.

## 9. 내보내기

Studio는 재생되는 모델의 바디를 작업기의 `--step-export` 요청(10절)으로 STEP 파일 하나에 내보냅니다.
AP242, 밀리미터, 바디마다 바디 ID 이름의 `MANIFOLD_SOLID_BREP` 하나, 각 면은 참조가 있으면 그 참조를
이름으로(없으면 이름 없음) 씁니다. 내보내기는 문서를 바꾸지 않고 기록 항목도 아닙니다. 재생되지 않는
모델은 내보내지 않습니다. 커널이 쓸 수 없는 바디는 `CAD_EXPORT` `kernel`과 `params.body`로 거부합니다.
내보낸 파일을 다시 읽으면 인수 허용오차 안에서 측정값이 같은 바디가 됩니다. 다시 읽은 바디의 면 참조는
새것(`face/<n>`)이고, 이름은 방향 잡기용으로만 보여 줍니다.

## 10. 작업기 프로토콜 6

프로토콜 6은 프로토콜 5 응답을 그대로 두고 다음을 더합니다.

- 모델 응답은 바디마다, 가져온 바디이면 `import`(`{"file", "item", "occurrence", "repaired"}`)를
  적고, 면 표의 `surface`에 B-spline·유리 B-spline 곡면 위의 면을 뜻하는 `bspline`이 생깁니다(`other`는
  회전, 압출, 트림, 오프셋 곡면에 남음);
- `--step-list`: 입력 `{"protocol": 6, "text"}`, 응답은 4절대로 `{"schema", "system", "warnings",
  "solids"}` 또는 `CAD_IMPORT` 거부;
- `--step-export`: 입력은 문서, 응답은 `{"text", "sha256", "bytes"}` 또는 거부;
- 4, 6, 7절의 거부.

Studio는 이전처럼 프로토콜 6과 고정된 커널 리비전을 확인합니다. 파일 텍스트는 요청에 담겨 작업기에
가며, 작업기는 경로를 읽지 않습니다.

## 11. 거부 코드와 호환

버전 6 코드가 적용됩니다. 새 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_IMPORT` | 쓸 수 없는 파일이나 가져오기. `params.reason` `encoding`, `size`, `hash`, `read`, `empty`, `item`, `open`, `invalid`(3·4절) |
| `CAD_EDGE` | 두 면이 공유하는 모서리가 없거나 여럿이거나, 모서리가 피처의 바디 위에 없는 모서리 항목. `params.reason` `none`, `several`, `body` |
| `CAD_FILLET` | 커널이 거부한 필렛. `params.reason` `too_large`, `kernel`, `empty`, `disconnected` |
| `CAD_CHAMFER` | 커널이 거부한 모따기. `params.reason` `kernel`, `empty`, `disconnected` |
| `CAD_FACE_EDIT` | 커널이 거부한 `offset_faces`나 `delete_faces`. `params.reason` `kernel`, `empty`, `disconnected` |
| `CAD_EXPORT` | STEP 쓰기가 거부한 바디. `params.body` |

정확히 같은 평면이 아닌 평면 면에는 `CAD_MESH_UNSUPPORTED` `surface`를 더 이상 주지 않습니다(8절). 코드를
더하는 변경은 두 언어의 이 표에 그 코드를 더합니다.

- **읽기.** 읽는 쪽은 버전 1–7을 받습니다. 버전 6 파일은 먼저 버전 6 문법으로 검사한 뒤 올립니다.
  `version`이 7이 되고 `next_id` 뒤에 `"files": []`가 들어갑니다. 다른 것은 바뀌지 않습니다. 버전 1–5는
  버전 6 11절대로 먼저 버전 6으로 올립니다.
- **저장**은 버전 7로 씁니다. 올린 파일은 원본과 같은 측정값, 참조, 조건, 메시 키로 재생됩니다.
- **이전 Studio**는 버전 6까지만 읽고 버전 7을 `CAD_VERSION_NEWER`로 거부합니다.
- **저장된 결과**는 그때 버전의 문서를 그대로 품습니다. 버전 7 문서의 결과는 파일을 품으므로 원래 STEP
  파일 없이 다시 계산됩니다.

## 12. 누가 무엇을 바꾸나

| 갈래 | 맡는 것 | 내놓는 것 |
|---|---|---|
| A — 스키마와 편집 | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, `workspace-cad-features.mjs`, `tools/studio_cad/document.rs`, `cad_replay.py`의 `check_document` | 버전 7 읽기·검증·저장; 버전 6에서 올리기; 해시·크기 검사가 있는 파일; 새 명령과 모서리 항목, 그 스키마 거부; 모서리 참조의 바디 이름 바꾸기; 파일과 가져오기를 한 항목으로 추가하고 쓰이지 않는 파일 지우기; 모서리 면을 통한 `CAD_FEATURE_IN_USE` |
| B — 작업기 | 새 `tools/studio_cad/step.rs`, 새 `tools/studio_cad/blend.rs`, `replay.rs` 명령 반복과 `features.rs`, `faces.rs`, `sample.rs`, `plc.rs`의 새 단계 | 프로토콜 6: `--step-list`, `--step-export`, 배치·유효성·복구가 있는 가져오기 단계; 면 쌍으로 모서리 찾기; 정확한 면 이력과 새 출처를 가진 필렛·모따기·오프셋·삭제 단계; `bspline` 곡면 종류; 정확히 같은 평면이 아닌 평면 면의 잠긴 표본; 4·6·7절 거부 |
| C — 메시, 풀이, 서버 | `cad_mesh.py`, `cad_heat.py`, `cad_replay.py`(프로토콜 검사와 새 작업기 요청), STEP 목록·내보내기용 Studio 서버 경로 | 가져오고 편집한 바디의 메시·열해석; Python의 프로토콜 6; 목록·내보내기 경로; 버전 6의 열린 항목인 독립 메셔보다 많은 사면체 수(4단계): 원인과 수정 또는 기록된 한계, 변경 전에 등록한 기준에 대해 |
| D — Studio | `workspace-cad-panel.mjs`, `workspace-cad-tree.mjs`, `workspace-cad-drag.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, `workspace-model3d-view.mjs`의 CAD 연결, 새 `workspace-cad-import.mjs`와 `workspace-cad-edges.mjs` | 파일 메뉴의 STEP 가져오기·내보내기; 가져오기 전 측정값·경고·복구가 보이는 솔리드 목록; 3D 보기에서 모서리 고르기(모서리는 두 면을 보여 줌); 피처 트리의 필렛·모따기·오프셋·삭제 편집; 오프셋을 만드는 끌기; 새 거부의 영어·한국어 문구 |

`workspace-cad-changes.mjs`, `workspace-cad-history.mjs`, `workspace-cad-selection.mjs`,
`workspace-cad-physics.mjs`는 버전 6 동작을 유지합니다. 이 중 하나를 바꿔야 하는 갈래는 이 문서를 통해
조율합니다. 조건 이전은 한 경로 `changeRecord → applyChangeRecord`를 유지합니다. B와 A는 6절이 정한
모서리 찾기에서 만납니다. C는 시험용으로 직접 만든 STEP 파일과 프로토콜 6 응답으로, D는 프로토콜 6
fixture로 먼저 시작할 수 있습니다. 인수 사례와 그 독립 기대값은 네 갈래와 따로 등록합니다. 이 문서가
버전 6 기대를 바꾸는 시험과 문서(기울어진 평면 면의 `surface` 거부)는 그 변경을 착지시키는 갈래가 이유와
5단계 사례를 적은 별도 커밋에서 고칩니다.

## 13. 구현 노트

위 규칙을 버전 7 구현이 어떻게 읽는지 적는 노트는 구현 갈래가 여기에 더합니다.
