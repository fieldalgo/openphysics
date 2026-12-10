# CAD 문서 버전 7: STEP 가져오기와 내보내기, 필렛, 모따기, 면 편집

[English](../../../../../packages/simcase/cad_document_v7.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 6](cad_document_v6.md)

**상태: 계획된 계약.** 이 문서는 Studio CAD 5단계의 첫 부분(5a), 곧 STEP 읽기·쓰기와 가져오거나 만든
모든 바디의 첫 편집의 계약입니다. Studio와 CAD 작업기는 아직 버전 7을 읽거나 쓰지 않습니다. 12절의
갈래가 구현하고, 인수 사례는 갈래와 따로 등록합니다. 나중에 계약을 고칠 수 있습니다. 고치는 변경은 이
문서와 영어 문서, 영향을 받는 시험을 함께 고칩니다.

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
- 어떤 평면 위의 평면 면이든 메시(버전 6은 축에 수직이 아닌 평면 대부분을 거부함). 평면과 해석 곡면은
  크기보다 잘지 않은 격자로 표본합니다.

셸, 스윕, 로프트, 패턴, 구배, 가져온 파일 교체, 떨어진 여러 사슬로 두 면이 공유하는 모서리, 조립 구속,
과도 열, 줄 발열, 구조는 이 버전에 없습니다.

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
    {"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 187, "occurrence": [0, 1]},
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

- `text`는 STEP 파일 전체를 바꾸지 않은 것입니다. Studio는 고른 파일을 바이트로 읽고, 잘못된 순서를
  거부하며 BOM과 모든 CR을 유지하는 UTF-8 디코더로 풉니다. STEP Part 21은 7비트 문자로 쓰므로 표준을
  따르는 파일은 모두 풀립니다. 풀리지 않거나 TAB·LF·CR 밖의 U+0000–U+001F 문자를 담은 파일은 요청 전에
  `CAD_IMPORT` `encoding`으로 거부하며, Studio는 변환하거나 고치지 않습니다. (이 문자들은 JavaScript와
  Python의 JSON 쓰기가 다르게 이스케이프해 바이트 안정성을 깨뜨립니다. DEL과 U+0080–U+009F는 둘 다 그대로
  쓰므로 허용합니다.)
- `bytes`는 `text`의 UTF-8 길이, `sha256`은 그 인코딩의 SHA-256(소문자 16진수)입니다. 문서를 읽을 때와
  파일을 추가할 때 검사하고, 항목을 그대로 두는 작업에서는 다시 검사하지 않습니다. 어긋나면
  `/files/<i>`에서 `CAD_IMPORT` `hash`이고 `params`는 `{"field"}`(`sha256` 또는 `bytes`)이므로, 손으로 고친
  텍스트가 통과하지 않습니다.
- `name`은 사용자가 고른 파일 이름으로 1–255 코드 포인트(아니면 `CAD_SCHEMA`), 표시에만 씁니다.
- **한도.** 문서의 파일은 모두 합쳐 최대 10 485 760바이트(10 MiB)입니다. 그것을 넘는 파일 추가나 그것을
  넘는 문서 읽기는 `CAD_IMPORT` `size`로 거부하며 `params`는 `{"bytes", "limit"}`, `bytes`는 새 파일을
  더한 합계입니다. 한도는 작업기가 파일의 솔리드를 나열하는 시간으로 정했습니다(10절).

파일은 고치지 않습니다. 가져온 형상을 바꾸는 일은 모두 피처입니다. 파일 추가와 그 파일에서 가져오기는
기록 항목 하나입니다. 이미 있는 항목과 `sha256`이 같은 파일을 추가하면 그 항목을 다시 씁니다. 어떤
`import`도 가리키지 않는 파일은 마지막 가져오기를 지운 편집과 같은 기록 항목에서 지웁니다. 그런 파일이
있는 문서를 읽으면 쓴 그대로 둡니다. 문서 단위는 파일에 적용되지 않습니다. STEP은 자기 길이 단위를
가집니다(4절).

**텍스트 사본.** Studio가 문서를 여럿 들고 있는 곳에서도 파일 텍스트는 한 번만 둡니다. Studio의 실행
취소 기록은 텍스트를 `sha256`별로 한 사본만 두고 바이트가 같은 JSON을 되살립니다. 세션 파일(과 그것으로
만드는 브라우저 복구 사본)은 각 텍스트를 `sha256`을 키로 한 최상위 표에 한 번 쓰고, 문서와 저장된 결과는
`text` 없는 `files` 항목을 가집니다. 세션을 읽으면 모든 문서와 기록이 정확히 되살아납니다. 따로 내보낸
기록은 자기 텍스트를 품습니다.

## 4. 가져오기 피처와 STEP 지원 범위

`{"op": "import", "id", "file", "body", "item", "occurrence"}`는 파일의 솔리드 하나로 새 바디 `body`를
만듭니다.

- `file`은 `files`의 항목을 가리킵니다(아니면 `/commands/<i>/file`에서 `CAD_ID_UNKNOWN`);
- `item`은 솔리드 표현 항목(`MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`, `FACETED_BREP`)의 STEP 개체 번호로,
  양의 안전 정수입니다;
- `occurrence`는 솔리드를 가진 부품의 배치 하나를 가리킵니다. 읽는 쪽 제품 트리에서 루트 제품 목록부터
  그 제품까지의 자식 위치(0부터) 목록, 예: `[0, 1]`. 제품 밖의 솔리드면 비어 있습니다. 이름이 아니라
  위치인 까닭은 두 번 배치된 부품 하나가 같은 item, 같은 제품 이름, 흔히 같은 인스턴스 이름을 갖기
  때문입니다. 위치는 최대 64개, 각각 0 이상의 안전 정수입니다. 파일 텍스트는 바뀌지 않고 읽는 쪽은
  고정되어 있으므로 경로는 같은 배치를 계속 가리킵니다.

바디는 그 경로를 따른 파일의 배치로 놓입니다. 가져오기는 `new` 피처입니다. `operation` 필드가 없고,
바디가 그 전에 있어서는 안 됩니다. 고칠 수 있는 필드는 `item`과 `occurrence`(같은 파일의 다른 솔리드
고르기)이고, `body`와 `file`은 고치지 않습니다.

**읽기.** 작업기는 커널의 공차 치유를 켜고 기본 검증 방식과 엄격도로 읽으며, 이 설정은 작업기에 고정되어
같은 파일은 같은 바디를 줍니다. 재생은 고른 솔리드만 읽고(`step_import_selection_shared`), 작업기는
파일 SHA-256, 선택, 고정된 커널·프로토콜을 키로 가져온 바디의 캐시(커널의 가져오기 저장소, 서버가 정한
디렉터리)를 둡니다. 캐시가 없거나 쓸 수 없으면 다시 읽을 뿐이고, 어떤 결과도 캐시에 기대지 않습니다.

**지원 범위.** 버전 7은 커널이 읽는 AP203, AP214, AP242(1–4판)를 지원합니다. 평면, 원통, 원뿔, 구,
토러스 곡면, B-spline과 유리 B-spline 곡면, 회전면과 직선 압출면, 트림면과 오프셋면, 직선, 원뿔곡선,
B-spline 곡선; SI 접두사가 붙은 미터 길이 단위와 변환 단위(인치)를 표현 문맥마다 읽으므로 솔리드는 자기
문맥의 단위를 씁니다; 배치(`AXIS2_PLACEMENT_3D`)와 조립 인스턴스. 좌표는 밀리미터가 되므로 바디는 문서
단위와 상관없이 같은 값으로 측정됩니다. 지원하지 않는 것: 매개변수 공간 곡선으로만 주어진 모서리,
커널이 인증하지 못하는 스플라인 오프셋, 대칭·배율 변환, 곡면 모델(`SHELL_BASED_SURFACE_MODEL`, 커널이
열린 바디로 읽음: `open`), 입력으로서의 검증 속성(진단용으로만 나열).

**가져오기 추가.** Studio는 파일을 작업기의 `--step-list` 요청(10절)으로 보냅니다. 작업기는 파일 전체를
읽고 읽는 순서대로 솔리드를 돌려줍니다. 솔리드마다 `item`, `occurrence`, 그 경로의 제품 `names`(표시용),
`name`, `closed`, `faces`, 배치된 솔리드의 측정값(부피, 넓이, 면·모서리·꼭짓점의 정확한 축 정렬 외곽
상자, mm), 있으면 파일의 검증 속성, 그리고 파일의 스키마·작성 시스템·읽기 경고입니다. 솔리드는 최대
10 000개까지 나열하며, 더 많은 파일은 `CAD_IMPORT` `read`로 거부하고 `params.message`에 개수를 적습니다.
사용자가 닫힌 솔리드를 하나 이상 고르면 각각이 `import` 명령 하나가 되어, 목록 순서대로 파일과 함께 기록
항목 하나에 들어갑니다. 열린 CAD 모델이 없으면 가져오기는 파일 이름(확장자 뺌)을 이름으로 한 밀리미터
단위의 새 버전 7 문서를 만듭니다.

**거부.** 닫히고 올바른 솔리드를 만들 수 없는 가져오기는 `/commands/<i>`에서 `CAD_IMPORT`로 거부하며
`params.reason`은 다음 순서에서 처음 맞는 것입니다.

| 이유 | 언제 | 추가 `params` |
|---|---|---|
| `read` | 읽는 쪽이 파일을 거부함(문법, 지원하지 않는 구성, 읽기 한도) | `message` |
| `empty` | 파일에 솔리드가 없음 | |
| `item` | `item`과 `occurrence`가 파일의 어떤 솔리드도 가리키지 않음 | `item`, `occurrence` |
| `open` | 읽은 솔리드가 닫히지 않음(빠진 면, 닫히지 않는 셸, 곡면 모델) | `faces`(읽은 면), `file_faces`(파일의 면), `message` |
| `invalid` | 닫힌 솔리드가 유효성 검사를 통과하지 못하고 복구로도 올바르게 되지 않음 | `checks`(`structure`, `geometry`, `smlib` 중), `message` |
| `encoding`, `size`, `hash` | 3절 | |

**복구.** 닫힌 솔리드가 유효성 검사를 통과하지 못하면 작업기는 커널의 `repair`를 `gap` 0.001 mm,
`patch_holes` 끔(면을 지어내지 않음), `heal_first` 켬으로 한 번 돌립니다. 복구된 솔리드가 올바르면
받아들이고, 모델 응답에 복구가 한 일(`repaired`: 다시 만든 것, 꿰맨 것, 치유한 것, 옮기거나 늘린 항목과
닫은 가장 큰 틈)을 적습니다. Studio는 가져오기가 재생되면 그것을 함께 보여 줍니다. 복구는 결정적이며
재생의 일부입니다.

## 5. 가져오거나 편집한 바디의 면 참조

버전 5 7절의 문법을 넓힙니다.

| 피처 | 참조 | 출처(작업기 프로토콜 6) |
|---|---|---|
| import | `<body>/<import>/face/<n>`, n은 면(`ADVANCED_FACE` 또는 `FACE_SURFACE`)의 STEP 개체 번호 | `<import>/face/<n>` |
| fillet | `<body>/<fillet>/round/<모서리 ID>` | `<fillet>/round/<모서리 ID>` |
| chamfer | `<body>/<chamfer>/bevel/<모서리 ID>` | `<chamfer>/bevel/<모서리 ID>` |

`offset_faces`와 `delete_faces`는 자기 면을 만들지 않습니다. 그다음은 버전 5 규칙이 적용됩니다. 면은
커널의 정확한 면 이력으로 뒤 피처를 지나도 출처를 유지하고, 연산이 새로 만든 면(세 라운드가 만나는
모서리의 굴리는 공 블렌드 등)은 출처가 없으며, 커널이 어떤 단계에 정확한 이력을 알려 주지 않으면
작업기는 그 피처를 `CAD_WORKER` `history`로 거부합니다.

**면 묶음.** 출처를 만드는 단계가 그 출처를 여러 면에 한꺼번에 줄 수 있습니다. 읽는 쪽은 주기 곡면 위의
STEP 면을 띠마다 한 면으로 나누고, 모서리 사슬을 따라가는 라운드나 베벨은 조각으로 나옵니다. 그런 출처는
그 면들을 함께, **묶음**으로 가리킵니다. 그 참조는 묶음의 모든 면을 가리키고, 조건, PLC 태그, 모서리
찾기는 그 모두에 적용됩니다. 묶음의 각 면이 뒤 피처에서 1:1로 유지되거나 수정되는 동안 묶음은 참조를
유지합니다. 뒤 피처가 묶음의 면을 나누거나 합치거나 지우면 묶음의 면들은 버전 5 규칙대로
모호해집니다(`unresolved_sources`에 오르고 조건을 받지 못함). 그 밖의 모든 면은 버전 5 규칙을 따릅니다.
면은 출처가 정확히 하나이고 다른 면이 그 출처를 갖지 않을 때만 참조를 가집니다.

닫힌 STEP 면(대부분의 쓰는 쪽이 구멍 벽을 주는 완전한 원통)은 이음 모서리, 곧 양쪽이 같은 면인 모서리를
가진 면 하나로 남습니다.

## 6. 모서리 참조

필렛이나 모따기는 모서리를 커널 번호나 점이 아니라 그곳에서 만나는 면으로 부릅니다. 모서리 항목은
`{"id", "faces": [<면 참조>, <면 참조>]}`이고 서로 다른 두 참조입니다(같은 참조가 두 번이면
`/commands/<i>/edges/<j>/faces`에서 `CAD_SCHEMA`). 쓰는 쪽은 한 함수(`workspace-cad-features.mjs`의
`edgeEntry`)를 거쳐 `commands`에서 피처 순서대로(같으면 문자열 순서로) 적고, 읽는 쪽은 어느 순서든 받고
쓴 그대로 둡니다.

모서리는 **두 면(또는 면 묶음)이 공유하는 모서리들**이며, 그 피처 앞의 명령이 만든 모델에서 찾습니다.

- 읽는 쪽은 각 참조의 피처 부분이 이 명령 앞의 명령을 가리키는지만 검사합니다(`/commands/<i>`에서
  `CAD_FEATURE_ORDER`). 모델에서 풀리지 않는 참조는 버전 5의 작업면 `on_face`처럼 작업기가
  `/commands/<i>/edges/<j>/faces/<k>`에서 `CAD_REF_UNRESOLVED`로 거부합니다;
- 공유하는 모서리들은 반원호 둘로 쓴 구멍 테두리처럼 **연결된 사슬 하나**여야 하며, 항목은 그 사슬 전체를
  가리킵니다. 공유하는 모서리가 없는 면은 `CAD_EDGE` `none`, 떨어진 사슬 여럿을 공유하는 면(D자 축의
  평면과 원통 등)은 `CAD_EDGE` `several`(`params.count`는 사슬 수)로 `/commands/<i>/edges/<j>`에서
  거부합니다. 그런 모서리는 이 버전에서 지원하지 않습니다;
- 모서리는 피처의 `body` 위에 있어야 합니다(`CAD_EDGE` `body`);
- 이음 모서리는 면 쌍으로 이름할 수 없고 필렛하지 않습니다. Studio는 두 면이 모두 참조를 갖지 않은
  모서리를 제공하지 않고, 어느 면에 참조가 없는지 알려 줍니다.

커널은 블렌드를 매끈한 사슬을 따라 퍼뜨리므로, 가리킨 사슬과 그것에 접선 연속인 모서리를 둥글게(또는
깎게) 합니다. 그 라운드나 베벨은 묶음 하나입니다(5절).

바디 이름을 바꾸는 편집은 그 바디를 가리키는 작업면 `on_face`의 `<body>` 부분을 같은 기록 항목에서
고칩니다. 조건은 버전 6처럼 변경 기록을 따라갑니다. 뒤 명령이 `body`나 `tools`로 가리키는 바디는 이름을
바꿀 수 없으며, 그 편집은 버전 5 9절과 같이 거부합니다(그 명령의 `body`나 `tools/<k>`에서
`CAD_ID_UNKNOWN`). 필렛, 모따기, `offset_faces`, `delete_faces`의 `edges`와 `faces`는 늘 그 명령의 `body`
위에 있으므로 이름 바꾸기가 필요 없습니다. 편집 뒤 모서리나 면 참조가 더 이상 풀리지 않으면 그 편집을 거부하고 마지막 유효 모델을 둡니다(버전 5 9절).
필렛, 모따기, `offset_faces`, `delete_faces`는 자기가 가리키는 면의 피처를 참조하므로, 그 피처를 지우면
`CAD_FEATURE_IN_USE`이고 그 명령이 `params.dependents`에 들어갑니다.

## 7. 필렛, 모따기, 면 편집 피처

| 명령 | 필드 | 효과 |
|---|---|---|
| `fillet` | `body`, `radius`, `edges` | 각 모서리를 일정한 `radius`로 둥글게 함. 모든 모서리를 커널 호출 한 번에 넣으므로 한 꼭짓점에서 만나는 라운드는 그곳에서 블렌드됨(셋이 만나면 굴리는 공) |
| `chamfer` | `body`, `distance`, `edges` | 각 모서리를 두 면에 같은 `distance`로 깎음 |
| `offset_faces` | `body`, `distance`, `faces` | 각 면을 바깥 법선을 따라 `distance`(음수: 재료 안으로)만큼 옮기고, 이웃 면이 늘거나 잘려 만나게 함. 곡면도 옮김(구멍 벽을 바깥으로 `d` 옮기면 구멍 반지름이 `d` 줄어듦) |
| `delete_faces` | `body`, `faces` | 면을 지우고 이웃 면을 늘려 틈을 닫음(관통 구멍의 벽을 지우면 구멍이 메워짐) |

`radius`, `distance`, `|distance|`는 문서 단위의 길이로, 변환 뒤 10⁻³–10³ mm(`CAD_RANGE`)이며 다른 모든
길이처럼 단위 변경 때 크기가 바뀝니다(오프셋의 부호는 유지). 오프셋 `distance` 0은 `CAD_RANGE`입니다.
`edges`와 `faces`는 항목이 하나 이상이고 같은 항목이 두 번 없습니다(`CAD_SCHEMA`). 각 피처는 그 `body`를
바꾸며, 그 바디는 앞선 `new` 피처나 가져오기가 만들고 소비되지 않았어야 합니다(버전 5 6절처럼
`{body, consumed_by}`와 함께 `CAD_FEATURE_ORDER`). 고칠 수 있는 필드는 `radius`와 `edges`, `distance`와
`edges`, `distance`와 `faces`, `faces`이고 `body`는 고치지 않습니다. 커널 결과는 연결된 닫힌 솔리드
하나여야 합니다. 거부는 `/commands/<i>`에서 `params.reason`과 함께 줍니다.

| 코드 | 이유 | 언제 |
|---|---|---|
| `CAD_FILLET` | `too_large` | 반지름이 모서리 둘레 면에 맞지 않음. `params.max_mm`은 커널이 정해진 시도 횟수 안에 만드는, 그보다 작은 가장 큰 반지름(유효숫자 3자리), 또는 `null` |
| `CAD_FILLET`, `CAD_CHAMFER` | `kernel` | 커널이 블렌드를 거부함 |
| `CAD_FACE_EDIT` | `kernel` | 커널이 면을 옮기거나 지우지 못함(바디 안에 자리를 남기지 않는 오프셋, 이웃이 틈을 닫지 못하는 삭제) |
| 셋 모두 | `empty`, `disconnected` | 버전 5 불리언처럼 결과가 비었거나 조각으로 나뉨 |

`kernel` 거부는 로그와 자세히 보기를 위한 커널의 영어 문장 `params.message`를 가집니다. Studio는 모든
거부 문구를 코드와 그 밖의 `params`로 만듭니다.

**변경 기록.** 버전 5 7절이 적용되며 `changeRecord`는 바꿀 필요가 없습니다. 면을 출처로 맞추기
때문입니다. 필렛은 각 모서리의 두 면을 유지하므로(`Modified`) 그 조건이 남습니다. 라운드는 새 참조를 가진
새 묶음이고 조건이 없습니다. 오프셋이나 삭제는 옮기거나 늘린 면을 출처와 함께 유지합니다.
`delete_faces`가 지운 면은 후속이 없으므로, 그 면의 조건은 이유 `deleted`로 `unresolved`가 되고(규칙 2)
사용자가 다시 고릅니다. 아무것도 조용히 이웃 면으로 옮기지 않습니다.

**면 끌기.** 버전 5 끌기는 그대로이고, 버전 5 끌기가 정의되지 않은 만든 피처의 면은 고칠 치수를 계속
알려 줍니다. 가져온 바디의 면, 또는 필렛·모따기·`offset_faces`·`delete_faces`가 만든 면을 끌면 놓을 때 그
면의 `offset_faces` 피처를 만들거나, 마지막 명령이 그 면 하나만의 `offset_faces`이면 그 `distance`를
고칩니다. Alt를 누르고 끌면 다른 면도 같습니다. 거리 0에서 끝난 끌기는 아무것도 기록하지 않거나 그 마지막
`offset_faces`를 지웁니다. 각각 기록 항목 하나입니다.

## 8. 메시

버전 6 8절이 가져오거나 만든 모든 바디에 적용되며, 다음이 바뀝니다.

- **격자 표본.** 평면 면과 원통·원뿔·구·토러스 위의 면은 면의 매개변수에 깐 엇갈린 정삼각 격자에서
  표본합니다. 변은 크기(면의 크기, `curve_tolerance_mm`를 맞출 때만 줄임)이고, 면으로 자른 뒤 매개변수
  평면의 제약 Delaunay 삼각분할로 모서리 표본과 잇고 Lawson flip을 합니다. 어느 삼각형 변도 그 중점의
  크기보다 길지 않고, 안쪽 점은 그 규칙을 위해서만 두며 더 잘게 두지 않고, 변을 공유하는 두 삼각형의
  네 점이 한 원 위에 있지 않습니다. `other`와 `bspline` 종류의 면은 버전 6 표본을 유지합니다.
- **어떤 평면 위의 평면 면.** 점들이 실수(double)에서 정확히 같은 평면에 있는 평면 면은 버전 6처럼
  facet 하나로 둡니다. 다른 평면 면은 더 이상 `CAD_MESH_UNSUPPORTED` `surface`로 거부하지 않습니다. 그
  격자 삼각형은 곡면처럼 잠기고 `curved`에 `deviation_mm`, 곧 PLC에 쓴 표본점이 정확한 평면에서 떨어진
  가장 큰 거리와 함께 오릅니다. 버전 6 8절의 넓이·부피 검사는 곡면의 것처럼 그것을 씁니다. 그런 면
  위의 접촉 영역은 곡면 위처럼 잠기고, 두 바디가 그곳에서 같은 삼각형을 씁니다.
- `--plc` 응답은 표본한 면마다 `{"tag", "triangles", "deviation_mm"}`를 적으므로, 면의 삼각형 수를 넓이 /
  (0.433 크기²)와 비교할 수 있습니다.
- 면 묶음(5절)은 그 참조로, 모든 면을 함께 태그합니다.

버전 6 8절의 메시 키는 형식이 그대로입니다. 파일 이름과 텍스트는 그것이 만드는 PLC를 통해서만 키에
들어갑니다. 두 컴퓨터는 작업기가 같은 PLC를 줄 때 같은 키를 줍니다. 인수 사례는 한 플랫폼 안에서만 키를
비교합니다.

## 9. 내보내기

Studio는 재생되는 모델의 바디를 작업기의 `--step-export` 요청(10절)으로 STEP 파일 하나에 내보냅니다.
AP242, 밀리미터, 바디마다 바디 ID 이름의 `MANIFOLD_SOLID_BREP`을 담은 제품 하나, 각 면은 참조가 있으면 그
참조를 이름으로(없으면 이름 없음), 시간 표시와 검증 속성 없음 — 그래서 같은 모델은 같은 바이트로
내보내집니다. 기본 파일 이름은 모델 이름에 `.step`입니다. 내보내기는 문서를 바꾸지 않고 기록 항목도
아닙니다. 풀리지 않은 조건이 있는 모델도 재생되면 내보냅니다(조건은 쓰지 않음). 재생되지 않는 모델은
재생의 거부 그대로 거부하고, 커널이 쓸 수 없는 바디는 `CAD_EXPORT` `kernel`과 `params.body`로
거부합니다. 내보낸 파일을 다시 읽으면 인수 허용오차 안에서 측정값이 같은 바디가 되며, 그 면 참조는
새것(`face/<n>`)입니다.

## 10. 작업기 프로토콜 6과 Studio 경로

프로토콜 6은 프로토콜 5 응답을 그대로 두고 다음을 더합니다.

- 모델 응답은 바디마다, 가져온 바디이면 `import`(`{"file", "item", "occurrence", "repaired"}`)를 적고,
  면 표의 `surface`에 B-spline·유리 B-spline 곡면 위의 면을 뜻하는 `bspline`이 생깁니다(`other`는 회전,
  압출, 트림, 오프셋 곡면에 남음);
- 표시 메시는 그린 모서리마다 그것이 경계인 두 면을 모두 둡니다. `edge_faces`는 모서리마다 면 번호 둘(면이
  하나인 모서리는 둘째가 2³²−1), `edge_first`는 각 모서리의 첫 선분 번호를 담으므로, Studio가 모서리를
  고르고 두 면을 보여 줄 수 있습니다;
- `--step-list`: 입력 `{"protocol": 6, "text"}`, 응답은 4절대로 `{"schema", "system", "warnings",
  "solids"}` 또는 `CAD_IMPORT` 거부;
- `--step-export`: 입력은 문서, 응답은 `{"text", "sha256", "bytes"}` 또는 거부;
- 4, 6, 7절의 거부.

Studio는 이전처럼 프로토콜 6과 고정된 커널 리비전을 확인합니다. 파일 텍스트는 요청에 담겨 작업기에 가며,
작업기는 경로를 읽지 않습니다.

**경로와 한도.** Studio는 `{"name", "text"}`를 받는 `POST /api/model3d/cad/step-list`(작업기의
`--step-list` 응답에 `text`의 `sha256`과 `bytes`를 더해 돌려줌)와 `{"doc"}`를 받는
`POST /api/model3d/cad/step-export`(작업기의 `--step-export` 응답을 돌려줌)를 둡니다. 둘 다 다른 CAD
경로의 Host·Origin 검사를 거칩니다. 파일 `text`를 뺀 문서는 JSON으로 최대 131 072바이트(버전 6 한도)이고,
CAD 요청 본문(재생, 메시, 열, 목록, 내보내기)은 최대 131 072 + 2 × 10 485 760바이트이며 넘으면 풀기 전에
HTTP 413으로 거부합니다. Studio는 작업기를 최대 20초 + 요청의 파일 텍스트 MiB당 3초 기다리고, 넘으면
`CAD_WORKER` `params.reason` `timeout`으로 거부합니다. (고정된 커널로 4코어 Linux에서 전체 읽기는 MiB당 약
1.4초, 고른 솔리드는 20 MiB에서도 1초 미만이었습니다. 한도 가까이의 빽빽한 솔리드 하나는 여전히 시간을
넘길 수 있고, 기다리지 않고 거부합니다.)

## 11. 거부 코드, 결과, 호환

버전 6 코드가 적용됩니다. 새 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_IMPORT` | 쓸 수 없는 파일이나 가져오기. `params.reason` `encoding`, `size`, `hash`, `read`, `empty`, `item`, `open`, `invalid`(3·4절) |
| `CAD_EDGE` | 두 면이 공유하는 모서리가 없거나 떨어진 사슬 여럿이거나, 모서리가 피처의 바디 위에 없는 모서리 항목. `params.reason` `none`, `several`, `body` |
| `CAD_FILLET` | 커널이 거부한 필렛. `params.reason` `too_large`, `kernel`, `empty`, `disconnected` |
| `CAD_CHAMFER` | 커널이 거부한 모따기. `params.reason` `kernel`, `empty`, `disconnected` |
| `CAD_FACE_EDIT` | 커널이 거부한 `offset_faces`나 `delete_faces`. `params.reason` `kernel`, `empty`, `disconnected` |
| `CAD_EXPORT` | STEP 쓰기가 거부한 바디. `params.body` |

`CAD_WORKER`에 `params.reason` `timeout`이 생깁니다(10절). 정확히 같은 평면이 아닌 평면 면에는
`CAD_MESH_UNSUPPORTED` `surface`를 더 이상 주지 않습니다(8절). 코드를 더하는 변경은 두 언어의 이 표에 그
코드를 더합니다.

**결과.** 버전 6 9절은 버전 6 문서처럼 버전 7 문서에도 적용됩니다. 재료와 열원의 출처는 문서뿐입니다.
버전 7 문서의 실행은 버전 6 9절이 정한 `cad-steady-heat-v3` 기록을 저장하되, 파일까지 포함한 버전 7
문서를 품으므로 원래 STEP 파일 없이 다시 계산됩니다. `-v3` 판독기는 버전 6이나 7의 내장 문서를 받고 그
버전의 규칙으로 검사합니다. 버전 6까지만 읽는 Studio는 그 문서를 거부하듯 그런 기록을 거부합니다. 기록은
그때 버전의 내장 문서를 그대로 둡니다. 버전 1–5 문서의 실행은 현재 버전인 버전 7로 올린 문서를 버전 6
9절의 실행 재료와 함께 품습니다. 세션 파일은 3절대로 텍스트마다 사본 하나만 둡니다.

**호환.**

- **읽기.** 읽는 쪽은 버전 1–7을 받습니다. 버전 6 파일은 먼저 버전 6 문법으로 검사한 뒤 올립니다.
  `version`이 7이 되고 `next_id` 뒤에 `"files": []`가 들어갑니다. 다른 것은 바뀌지 않습니다. 버전 1–5는
  버전 6 11절대로 먼저 버전 6으로 올립니다.
- **저장**은 버전 7로 씁니다. 올린 파일은 원본과 같은 측정값, 참조, 조건, 메시 키로 재생됩니다. 다만
  버전 6이 `surface`로 거부하던 평면 면은 이제 메시되고, 8절이 격자로 표본하는 면은 다른 PLC를 주므로 그런
  면이 있는 모델은 새 메시 키를 받습니다.
- **이전 Studio**는 버전 6까지만 읽고 버전 7을 `CAD_VERSION_NEWER`로 거부합니다.

## 12. 누가 무엇을 바꾸나

| 갈래 | 맡는 것 | 내놓는 것 |
|---|---|---|
| A — 스키마와 편집 | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, `workspace-cad-features.mjs`, `workspace-model3d-history.mjs`, `tools/studio_cad/document.rs`, `cad_replay.py`의 `check_document`, `workspace-cad-heat-record.mjs` | 버전 7 읽기·검증·저장; 버전 6에서 올리기; 인코딩·해시·크기 검사가 있는 파일(JavaScript와 Rust의 동기 SHA-256, 새 의존성 없음); 새 명령과 모서리 항목, 그 스키마 거부와 `edgeEntry`; 참조의 바디 이름 바꾸기; 파일과 가져오기를 한 항목으로 추가, 파일 재사용과 지우기; 가리키는 면을 통한 `CAD_FEATURE_IN_USE`; 실행 취소 기록에서 텍스트 사본 하나; 버전 7 문서의 `-v3` 기록 |
| B — 작업기 | 새 `tools/studio_cad/step.rs`, 새 `tools/studio_cad/blend.rs`(모서리 찾기와 피처 단계; 필렛·모따기·오프셋·삭제는 커널 자체의 것), `replay.rs` 명령 반복과 `features.rs`, `faces.rs`, `sample.rs`, `plc.rs`의 새 단계 | 프로토콜 6: `--step-list`, `--step-export`, 선택·배치·치유·유효성·복구·가져오기 캐시가 있는 가져오기 단계; 면 묶음; 면 쌍과 사슬로 모서리 찾기; 정확한 면 이력을 가진 필렛·모따기·오프셋·삭제 단계; `bspline` 곡면 종류; 면별 삼각형 수를 알리는 8절 격자 표본(4단계 열린 항목, 곧 곡면 벽을 크기보다 몇 배 잘게 표본해 독립 메셔보다 사면체가 많던 원인도 여기서); 4·6·7절 거부 |
| C — 메시, 풀이, 서버 | `cad_mesh.py`, `cad_heat.py`, `cad_replay.py`(프로토콜 검사, 새 작업기 요청과 그 크기·시간 한도), `model3d_api.py`, 새 경로 둘 | 가져오고 편집한 바디의 메시·열해석; Python의 프로토콜 6; 10절 한도와 캐시 디렉터리를 가진 경로; `cad_heat.py`의 버전 7 문서 `-v3` 기록; 표시 메시의 `edge_faces` 쌍과 `edge_first`; B의 격자를 등록된 사면체 기준으로 확인 |
| D — Studio | `workspace-cad-panel.mjs`, `workspace-cad-tree.mjs`, `workspace-cad-drag.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, `workspace-model3d-session.mjs`, `workspace-model3d-view.mjs`의 CAD 연결, 새 `workspace-cad-import.mjs`와 `workspace-cad-edges.mjs` | 3절의 엄격한 디코딩을 거친 파일 메뉴의 STEP 가져오기·내보내기; 가져오기 전 측정값·검증 속성·경고가 보이는 솔리드 목록과 재생 뒤 복구가 한 일; 3D 보기에서 모서리 고르기(모서리는 두 면을 보여 줌); 피처 트리의 필렛·모따기·오프셋·삭제 편집; 7절의 끌기; 세션 파일과 복구에서 텍스트 사본 하나; 새 거부의 영어·한국어 문구 |

`workspace-cad-changes.mjs`, `workspace-cad-selection.mjs`, `workspace-cad-physics.mjs`는 버전 6 동작을
유지합니다. 이 중 하나를 바꿔야 하는 갈래는 이 문서를 통해 조율합니다. 조건 이전은 한 경로
`changeRecord → applyChangeRecord`를 유지합니다. B와 A는 6절이 정한 모서리 찾기에서 만납니다. C는 시험용으로
직접 만든 STEP 파일과 프로토콜 6 응답으로, D는 프로토콜 6 fixture로 먼저 시작할 수 있습니다. 인수 사례와 그
독립 기대값은 네 갈래와 따로 등록하며, 사면체 기준은 B의 격자 변경 전에 등록합니다. 이 문서가 버전 6 기대를
바꾸는 시험과 문서(기울어진 평면 면의 `surface` 거부, 예를 들어 `tests/simcase/test_studio_cad_heat.py`의
기울어진 상자; 격자가 바꾸는 메시 키와 개수)는 그 변경을 착지시키는 갈래가 이유와 5단계 사례를 적은 별도
커밋에서 고칩니다.

## 13. 구현 노트

위 규칙을 버전 7 구현이 어떻게 읽는지 적는 노트는 구현 갈래가 여기에 더합니다.

- **요청 한도(C 갈래).** `cad_replay`는 131 072바이트를 작업기에 보내는 문서 그대로(압축 JSON, 비ASCII 문자는
  이스케이프하지 않음) 재되, 파일 항목마다 `text`를 빼고 잽니다. 그보다 큰 문서는 작업기를 띄우기 전에 서버
  거부 `CAD_SIZE`로 거부합니다. 시간 한도는 요청에 든 파일 `text`의 UTF-8 바이트로 셉니다. 한도를 넘긴 작업기는
  문서 버전과 상관없이 예전 `CAD_TIMEOUT` 대신 `CAD_WORKER`와 `params.reason` `timeout`을 줍니다. 서버는
  3절의 `sha256`과 합계 10 MiB를 검사하지 않습니다. 그 검사는 문서 판독기가 합니다.
- **STEP 경로와 가져오기 캐시(C 갈래).** `step-list`는 정확히 `{"name", "text"}`만 받습니다(`name`은 1–255 코드
  포인트이고 작업기에 가지 않습니다). TAB·LF·CR을 뺀 C0 제어 문자(U+0000–U+001F)나 짝 없는 서로게이트가
  든 텍스트(`CAD_IMPORT` `encoding`; DEL과 C1 문자는 받습니다)와 10 MiB를 넘는 텍스트(`CAD_IMPORT` `size`)는 Studio 화면처럼 작업기를 띄우기 전에 거부합니다.
  시간 한도는 20 s + 텍스트 MiB당 3 s입니다. `step-export`는 작업기가 준 `sha256`과 `bytes`가 그 `text`와 맞는지
  확인합니다. 가져오기 캐시는 `OPENPHYSICS_CAD_CACHE`가 있으면 그 디렉터리(빈 값이면 캐시 없음), 없으면
  `$XDG_CACHE_HOME/openphysics/cad-import`나 `~/.cache/openphysics/cad-import`입니다. 서버는 그 디렉터리를 모드
  700으로 만들고, 다른 사용자가 소유하거나 다른 사람이 쓸 수 있는 디렉터리는 쓰지 않습니다. 서버는 그 경로(절대
  경로)를 모든 작업기 요청에 환경 변수 `OPENPHYSICS_CAD_STEP_CACHE`로 주고, 캐시가 없으면 작업기 환경에서 그
  변수를 지웁니다. 그래서 작업기는 서버가 고르지 않은 디렉터리를 쓰지 않습니다.
- **읽기와 쓰기(A 갈래).** `workspace-cad-schema.mjs`(Studio)와 `tools/studio_cad/document.rs`(작업기)는
  같은 검사와 같은 올리기를 하고, 문서 오류마다 같은 코드, 포인터, `params`를 줍니다
  (`tests/simcase/studio_cad_schema.cjs`). 버전 6 파일은 먼저 버전 6 문법으로 검사하고(`files` 키나 버전 7
  명령은 `CAD_SCHEMA`), 올린 뒤 버전 7로 검사합니다.
- **검사 순서.** 파일 항목의 키와 형식은 `next_id` 바로 다음에 검사하고, 이어서 작업면, 명령(새 명령의
  필드: `item`은 양의 안전 정수, `occurrence`는 0 이상의 안전 정수 최대 64개, `edges`는 1–64개, `faces`는
  1–128개), 버전 6 목록과 조건의 키와 형식을 봅니다. 다음은 식별자를 파일, 명령(모서리 항목의 ID는 그 명령
  다음), 작업면, 재료, 조건 순서로 봅니다. 그다음 파일마다 차례로 제어 문자(`encoding`), `bytes`,
  `sha256`(`hash`, `params.field`)을 보고 마지막에 합계(`/files`에서 `size`)를 봅니다. 그다음 명령을 버전 5
  14절대로 검사합니다. 가져오기의 `file`(`CAD_ID_UNKNOWN`), 그리고 필렛, 모따기, 면 편집의 `body`(`new`
  피처나 가져오기가 만들고 소비되지 않은 바디), 가리키는 면마다 그 피처 부분이 이 명령이나 뒤 명령을
  가리키지 않는지(`/commands/<i>`에서 `CAD_FEATURE_ORDER`; 어느 명령도 정의하지 않는 이름은 작업기가
  판단), 마지막으로 크기(`CAD_RANGE`)입니다.
- **해시.** Studio는 SHA-256을 동기적으로 직접 계산하고(`workspace-cad-sha256.mjs`, Node의 값과 맞춰 시험),
  작업기는 고정된 커널 빌드의 `sha2` crate로 계산합니다(`document.rs`의 `sha256_hex`). Studio는 마지막으로
  검사한 텍스트 여덟 개의 다이제스트를 기억해, 파일 항목을 그대로 두는 연산은 다시 해시하지 않습니다.
  브라우저에서 10 MB에 약 0.2초입니다. `isFileText`가 하나뿐인 인코딩 검사입니다(TAB·LF·CR 밖의
  U+0000–U+001F). Studio는 짝 없는 서로게이트도 `encoding`으로 거부하며, 작업기는 이를 받을 수 없습니다(JSON
  읽기가 `CAD_SCHEMA`로 거부).
- **문서 크기.** 두 읽기는 파일의 `text`를 뺀 문서를 압축 JSON의 UTF-8 바이트로 세고(`documentBytes`),
  131 072를 넘으면 파일 항목의 키를 본 바로 뒤에 `CAD_SIZE`(경로 없음)로 거부합니다. JavaScript, Rust,
  Python은 숫자를 다르게 쓸 수 있어(`1e-05`, `1e-5`, `0.00001`) 한도 근처에서 몇 바이트 어긋날 수 있습니다.
  서버(`cad_replay`)의 셈이 최종이고, Studio의 셈은 미리 알리는 용도입니다.
- **편집(A 갈래).** `workspace-cad-features.mjs`의 `addImport(doc, {name, text, solids})`는 파일을
  더하거나(같은 `sha256`과 `bytes`의 항목이 있으면 재사용) 고체마다 가져오기 하나를 `next_id`의 ID(파일, 그다음
  고체마다 가져오기와 바디)로 한 연산에 더합니다. 피처 편집은 편집 전에는 가져오기가 가리켰고 편집 뒤에는
  아무도 가리키지 않는 파일을 지웁니다. 편집 전에도 아무 가져오기가 가리키지 않던 파일은 둡니다.
  `edgeEntry(doc, faces, id)`는 모서리 항목의 면을 그 피처 명령의 순서로, 같으면 문자열 순서(`<`)로 씁니다.
  `addFeature`와 `editFeature`는 ID 없는 모서리 항목에 `next_id`의 ID(접두어 `e`)를 줍니다.
  `featureDependents`는 모서리와 면 편집이 가리키는 면을 셉니다. 가져오기는 `workspace-cad-physics.mjs`에서도
  바디를 만드는 명령입니다(바디 항목, 실행 재료). 이것이 `workspace-cad-physics.mjs`의 유일한 변경이며,
  12절에 따라 조정 세션을 거쳐 합의했습니다. 단위 변경은 `radius`와 `distance`의 크기를 바꾸고 오프셋의
  부호는 지킵니다. 바디 이름 바꾸기는 작업면 `on_face`를 고치고, 뒤 명령이 가리키는 바디의 이름 바꾸기는
  읽기가 거부합니다. `offsetFaceDrag(doc, face, distance)`는 7절 끌기의 문서 쪽입니다. 마지막 명령이 그 면
  하나의 `offset_faces`이면 고치거나 지우고, 아니면 하나를 더합니다. `blankCadDocument(name, unit)`은 새 빈
  문서를 만듭니다.
- **실행 취소 기록.** `Model3dHistory`는 `workspace-model3d-history.mjs`에 있습니다(`workspace-model3d.mjs`가
  다시 내보냄). 항목마다 파일 텍스트를 그 `sha256`과 길이를 가리키는 표시로 바꿔 저장하고, 어느 항목이
  가리키는 동안 텍스트를 한 벌만 두며, 항목의 전체 JSON 텍스트를 바이트 그대로 돌려줍니다(`items`, `text`,
  `undo`, `redo`).
- **작업기.** 작업기는 버전 7 명령을 읽습니다. 가져오기, 필렛, 모따기, 면 편집 단계는 B 갈래의 것이며,
  그것이 들어오기 전까지 그런 명령을 `/commands/<i>`에서 `CAD_REPLAY`로 거부합니다. `--upgrade`는 `files`를
  `next_id` 뒤에, 모서리 항목의 키를 `id`, `faces` 순서로 씁니다.
