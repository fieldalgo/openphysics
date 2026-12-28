# CAD 문서 버전 12: 매개변수 훑기, 비교, 내보내기

[English](../../../../../packages/simcase/cad_document_v12.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 11](cad_document_v11.md) · [버전 10](cad_document_v10.md) · [버전 13](cad_document_v13.md)

**상태: 계약, 구현됨.** 이 문서는 Studio CAD 6단계의 셋째 부분(6c)의 계약입니다. 한 스터디를 모델의
매개변수 하나의 여러 값으로 돌리기, 두 실행 비교, 메시와 결과 내보내기, 실행 전에 아는 크기 한도, 배포물의
고지와 점검을 다룹니다. Studio와 CAD 작업기는 버전 12를 읽고 검사하며 현재 버전으로 올립니다.
[스윕 인수 코퍼스](cad_sweep_acceptance.md)에 등록한 29건이 모두 연결되어 돕니다. 나중에 계약을 고칠 수 있습니다. 고치는 변경은 이 문서와 영어 문서, 영향을 받는 시험을 함께 고칩니다.

버전 12는 [버전 11](cad_document_v11.md)을 넓힙니다. 이 문서가 다시 적지 않은 규칙은 버전 11의 해당 절이
그대로 적용되고, 그것을 거쳐 버전 10부터 4까지 적용됩니다. 버전 12가 더하는 것:

- 스터디 종류 하나, `sweep`: 문서의 스터디 하나(또는 정상 열 실행)를 **매개변수** 하나의 값마다 한 번씩
  돌립니다. 매개변수는 스케치 치수, 피처의 수치 필드, 재료 속성, 조건 값, 바디의 열원 밀도 가운데 하나이고
  값은 2개에서 16개입니다;
- 기록 `cad-sweep-v1`: 점마다 값, 그 점의 메시 키, 결과의 **요약**, 또는 그 점을 멈춘 거부(나머지 점은 멈추지
  않음);
- 모든 기록 종류의 **요약**(이름 붙은 스칼라의 평평한 목록)과, 같은 스터디의 두 기록 **비교**;
- 내보내기: 메시는 Gmsh MSH 4.1, 결과는 VTU, 요약과 훑기는 CSV, 그리고 재현 꾸러미;
- 메시 전 메모리 추정과 한도, 기록 곁의 측정 시간과 메모리, 지원하는 형상과 물리를 적은 한 문서, 작업기
  바이너리의 고지.

매개변수 둘 이상을 한꺼번에 훑기, 최적화, 훑기의 훑기, 메시 크기 훑기(수렴 연구), 다른 메시 위 장
비교(보간)는 이 버전에 없습니다(14절).

**왜 새 버전인가.** 버전 11 읽기는 모르는 스터디 종류를 그 `kind`에서 `CAD_SCHEMA`로 거부합니다. 그래서
훑기가 있는 버전 11 파일은 그 자리에서 거부되고, 착지한 뒤 버전 11의 뜻을 바꾸는 것은 허용되지 않습니다.
버전 12 파일은 버전 11 읽기가 `CAD_VERSION_NEWER`로 거부합니다. 버전 11에서 올리기는 버전만 바꿉니다.

## 1. 문서

```json
{
  "format": "openphysics-cad",
  "version": 12,
  "name": "Busbar",
  "unit": "mm",
  "next_id": 9,
  "files": [],
  "workplanes": [],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "XY",
     "points": [{"id": "a", "xy": [0, 0]}, {"id": "b", "xy": [20, 0]}, {"id": "c", "xy": [20, 10]},
                {"id": "d", "xy": [0, 10]}],
     "lines": [{"id": "bottom", "start": "a", "end": "b"}, {"id": "right", "start": "b", "end": "c"},
               {"id": "top", "start": "c", "end": "d"}, {"id": "left", "start": "d", "end": "a"}],
     "arcs": [], "circles": [],
     "constraints": [{"id": "origin", "kind": "origin", "point": "a"},
                     {"id": "align-bottom", "kind": "horizontal", "line": "bottom"},
                     {"id": "align-right", "kind": "vertical", "line": "right"},
                     {"id": "align-top", "kind": "horizontal", "line": "top"},
                     {"id": "align-left", "kind": "vertical", "line": "left"},
                     {"id": "length", "kind": "length", "line": "bottom", "value": 20},
                     {"id": "width", "kind": "length", "line": "right", "value": 10}]},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 5, "flip": false}
  ],
  "materials": [
    {"id": "mat4", "name": "Copper", "thermal_conductivity": 390, "electrical_conductivity": 58000000}
  ],
  "bodies": [{"body": "body3", "material": "mat4"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc5", "kind": "potential", "volts": 0.01, "faces": ["body3/extrude2/sketch1/side/left"],
     "unresolved": []},
    {"id": "bc6", "kind": "potential", "volts": 0, "faces": ["body3/extrude2/sketch1/side/right"],
     "unresolved": []}
  ],
  "studies": [
    {"id": "study7", "name": "Resistance", "kind": "electric"},
    {"id": "study8", "name": "Length sweep", "kind": "sweep", "study": "study7",
     "parameter": {"kind": "dimension", "sketch": "sketch1", "constraint": "length"},
     "values": [10, 20, 40, 80]}
  ]
}
```

두 전극 사이의 20 × 10 × 5 mm 구리 막대입니다. `study8`은 막대 길이를 10, 20, 40, 80 mm로 두고 전기 스터디
`study7`을 돌립니다. 점마다 저항은 `L / (σ A)`입니다.

키는 보인 순서로 씁니다. 버전 11처럼 읽기는 모든 단계에서 모르는 키를 거부합니다.

## 2. 식별자

버전 11의 2절이 적용됩니다. 훑기의 ID는 모든 스터디처럼 접두어 `study`를 씁니다.

## 3. 단위

버전 11의 3절이 적용됩니다. 훑기의 값은 매개변수가 가리키는 필드의 단위입니다. 길이는 문서 단위, 각도는
도, 개수는 정수, 물리 값은 버전 10이나 11 3절의 SI 단위입니다. 단위를 바꾸면 매개변수가 길이(길이, 거리,
반지름, 지름, 좌표 치수, 또는 `depth` 같은 피처 길이)인 훑기의 값이 함께 바뀌고, 이 문서의 다른 것은
바뀌지 않습니다.

## 4. 재료

버전 11의 4절이 그대로 적용됩니다.

## 5. 스터디

버전 12는 종류 `sweep`을 더합니다. 키는 `id`, `name`, `kind`, `study`(선택), `parameter`, `values`이며 이
순서로 씁니다.

- `study`는 훑기가 돌리는 스터디를 가리킵니다. `sweep`이 아닌 아무 종류의 문서 스터디입니다. 없으면 훑기는
  버전 6의 정상 열 실행(스터디 없는 실행)을 돌립니다. 없는 스터디는 `/studies/<i>/study`에서
  `CAD_ID_UNKNOWN`이고, 그곳에 훑기를 적으면 같은 경로에서 `CAD_SCHEMA`입니다.
- `parameter`는 다음 가운데 하나입니다.

  | `kind` | 다른 키 | 가리키는 필드 |
  |---|---|---|
  | `dimension` | `sketch`, `constraint` | 치수 구속의 `value`(버전 5 5절: `length`, `coordinate`, `distance`, `radius`, `diameter`, `angle`) |
  | `feature` | `feature`, `key` | 명령의 수치 필드: 그 명령에 있는 `depth`, `angle`, `diameter`, `radius`, `distance`, `thickness`, `spacing`, `count`, `pitch`, `turns`(`pitch`와 `turns`는 나선 경로의 것) |
  | `material` | `material`, `key` | 버전 10이나 11 4절의 속성, 또는 `thermal_conductivity` |
  | `condition` | `condition`, `key` | 조건 종류의 값 필드(`displacement` 성분은 그 조건에 있을 때만). 크기가 메시 키를 바꾸는 `mesh_size` 조건은 아님 |
  | `body` | `body`, `key` | 바디 항목의 `heat_source_density`(버전 6 4절. 그 값이 없는 항목은 값을 받음) |

  문서에 없는 이름은 `/studies/<i>/parameter/<key>`에서 `CAD_ID_UNKNOWN`이고, 대상이 받지 않는 키는 그곳에서
  `CAD_SCHEMA`입니다.
- `values`는 서로 다른 수 2개에서 16개를 오름차순으로 담고, 점은 그 순서로 돕니다(Studio는 입력을 정렬하고
  알리며, 같은 값은 거부함). 배열이 아니거나 값이 2개보다 적거나 16개보다 많으면 `/studies/<i>/values`에서
  `CAD_SCHEMA`이고, 수가 아니거나 앞 값보다 크지 않은 값(같은 값 포함)은 `/studies/<i>/values/<k>`에서
  `CAD_SCHEMA`입니다. 각 값은 그 값을 쓸 필드의 범위로 검사하며(`/studies/<i>/values/<k>`에서 그 필드의
  문구로 `CAD_RANGE`, 또는 필드 자신의 코드), `count` 값은 정수여야 합니다(그곳에서 `CAD_SCHEMA`). 값이 올바른
  모델을 주는지(풀리는 스케치, 한도 안의 패턴, 확정되는 면)는 읽기가 아니라 그 점을 돌릴 때 정합니다.
- 훑기도 문서의 스터디 16개에 셉니다.

**점**은 매개변수의 필드에 값 하나를 쓰고 다른 모든 키는 그대로 둔(훑기 항목 포함) 문서입니다.
필드가 없던 곳에 쓰는 값(재료 속성, 바디 항목의 `heat_source_density`)은 작성기 키 순서의 제자리에
들어갑니다(재료 속성은 버전 11 4절의 순서, 바디 항목은 `body`, `material`, `heat_source_density`,
`mesh_size`). `cadSweepPoint(doc, sweep, k)`가 점 `k`를 줍니다. 서버도 같은 문서를 쓰며, 둘은 같은 등록
고정 자료로 시험합니다(13절).

## 6. 조건

버전 11의 6절이 그대로 적용됩니다.

## 7. 편집 연산과 실행 취소

버전 11의 7절이 적용됩니다. `addStudy`와 `editStudy`는 종류 `sweep`과 그 키를 받으며, 종류가 바뀌면 새
종류가 받지 않는 것을 버립니다. 훑기가 가리키는 것(그 스터디, 매개변수의 피처·스케치·치수 구속, 재료, 조건, 바디 항목)을
지울 연산은 그 항목의 경로에서 `CAD_FEATURE_IN_USE`로 거부합니다. `params`는 버전 11처럼 항목을
가리킵니다(`{study, dependents}`, `{feature, dependents}`, `{material, dependents}`,
`{condition, dependents}`, `{body, dependents}`, 또는 치수 구속이면 `dimension`이 `<sketch>/<constraint>`인 `{dimension, dependents}`).
`dependents`는 문서 순서의 훑기입니다. 조건의 면을 빼더라도 훑기가 가리키는 동안은 면이 없어도 그 조건을
남깁니다. 단위를 바꾸면 3절의 훑기 값이 바뀝니다.

## 8. 메시와 한도

점마다 버전 11이 실행을 메시하듯 메시합니다. 재생, PLC, 메시, 그리고 서버가 메시 전에 계산하는 그 점의 메시
키입니다. 형상이 바뀌지 않는 점(`material`, `condition`, `body` 매개변수)은 다른 점과 메시 키가 같습니다. 서버는 한 번 메시해 메시를 다시
써도 되며, 그때도 점마다 메시 키를 알립니다.

**메시 전.** 버전 6 8절의 예상 사면체 수는 메시가 실제로 주는 수가 아닙니다. 15절의 보정 메시 15개에서 메시는 그
0.789배에서 1.854배를, 등록 모음 전체에서는 0.55배에서 2.24배를 주었습니다([7c단계 3.1절](cad_stage7c.md#31-예상-사면체의-경계-항)). 7c단계부터 이 수는 표면 등급화 항 `K × G`를 더합니다([7c단계 3.1절](cad_stage7c.md#31-예상-사면체의-경계-항)).
버전 12는 그 추정을 `CAD_MESH_LIMIT`(`reason` `elements`나 `time`, 버전 6과 9)에 그대로 두고
**보정 추정**을 더합니다. 예상 사면체 수에 풀이 부분이 등록 모음에서 맞춘 배율(메시 수와 예상 수 비의 최댓값,
15절에 적음)을 곱한 값, 그로부터의 절점 수, 그리고 같은 방식으로 맞춘 스터디 종류별 모형에서 얻은 풀이의
예상 최대 메모리입니다. 보정 메모리가 실행 하나의 서버 메모리 한도를 넘는 실행은 메시 전에 `reason`
`memory`의 `CAD_MESH_LIMIT`으로 거부하며, `params`는 MB 단위의 `{"reason", "estimate", "limit"}`입니다. 메시
전 검사는 `time`, `elements`, `memory` 순서입니다. `time`은 버전 9 7절의 F 한도(`estimate` F, `limit` 400)입니다.
작업기는 `--plc`를 위해 문서를 재생하면서 구멍, 패턴, 대칭을 적용하기 직전마다 F를 세고, F가 400을 넘는 즉시
그 불리언 연산 전에 거부합니다. 그래서 재생된 PLC가 있어야 하는 `elements`(요소 한도 사면체 600 000에 대한
추정)보다 먼저 옵니다. 이 거부는 버전 9 결정의 구현이며, 6c 단계 전에는 빠져 있었습니다. 버전 12는 그 `params`를 버전 9
6절이 말한 초가 아니라 개수로 정합니다: `estimate`는 F(곡면 수 × 적용 수, 작업기가 재생 중 센 값), `limit`는
400입니다. 초 단위 시간은 기계마다 다르고, 버전 9의 시간 모형은 F = 400에서 19.2 s(1.6 + 0.02·F + 6e-5·F²)로
작업기의 20 s보다 작으며, 초를 보낸 구현은 없었습니다.
메시 전 거부의 `estimate`는 같은 문서와 설정에 대해 추정 경로가 주는 값입니다: `memory`는 정수로 올린 MB,
`elements`는 사면체의 정수 개수입니다. 한도가 정수이므로 올리기 전의 값과 비교해도 판정은 같습니다.

메모리 한도는 기본 8192 MB이고([버전 16 31절](cad_document_v16.md#31-풀이의-메모리-한도)부터는 컴퓨터 메모리의 4분의 3이며, 읽을 수 없을 때만
8192 MB입니다. 아래의 수는 8192 MB의 것입니다), 서버는 환경 변수 `OPENPHYSICS_CAD_MEMORY_LIMIT_MB`로 다른 값을 둘 수
있습니다(기본값과 그 측정은 15절 그대로). 이 변수는 양의 정수 MB(`4096`이나 `4096.0`)만 받으며, 그 밖의
값(`115.5`, `0`, 음수 등)은 서버가 읽을 때 `ValueError`를 냅니다. 위의 올림 규칙이 정수 한도를 필요로 하기
때문입니다. 요소 한도 안에서 8192 MB에 닿을 수 있는 것은 구조
실행뿐입니다. 메시 전에는 예상 사면체 약 477 000개(1.86 × 477 470 × 9.061 / 1000 + 145 = 8192), 메시 뒤에는
사면체 약 888 100개를 넘으면 거부합니다. (버전 16 21.2절부터 한 메시에서 한 번 푸는 1차 구조는 1.86배가 아니라 센 수의 1.2배로 잡으며,
그러면 메시 전 거부는 약 740 000개부터로, 버전 16 24절이 구조가 든 실행에 주는 요소 한도 750 000개 바로 아래입니다.) 열과 전기 실행은 요소 한도에서 3 770 MB 아래입니다. 과도 열
실행의 이력은 버전 10 10절이 묶으므로(값 2·10⁷개 이하, 약 160 MB) 실제로는 메모리로 거부되지 않습니다.
추정 경로:

- `POST /api/model3d/cad/estimate`에 `{doc, study, h_mm, curve_tolerance_mm}`을 보내면 메시 전에
  `{ok, tetrahedra, nodes, memory_mb, time_s, limits: {tetrahedra, memory_mb, time_s}}`(보정 값. 사면체,
  절점, MB는 정수로 올림, `time_s`는 0.1 s로 올림. `limits`는 사면체 600 000, 메모리 한도, 스터디 시간 한도
  900 s), 또는 실행이 메시 전에 낼 거부를 답합니다. 훑기에는 `{ok, points, time_s, limits}`로 답하며, `points`는
  점마다 항목 하나(그 형태이거나 그 점의 거부)이고 `time_s`는 거부되지 않은 점들의 합입니다. 훑기 자체가
  틀리면(경로가 `/studies/<sweep>` 아래인 거부) 점별이 아니라 그 거부 하나로 답합니다. Studio는 실행을
  시작하기 전에 이를 보여 줍니다. 메모리와 시간 모형은 15절에 적습니다. 메모리 모형은 스터디 종류마다 `memory_mb = a + b × tetrahedra`이고,
  절점 수는 사면체 수에서 추정합니다. 풀이 부분이 등록 모음의 실행마다 최대 메모리로 계수를 맞추고, 잰 커밋과
  함께 15절에 적습니다.

**메시 뒤, 풀이 전.** 정확한 검사는 메시로 합니다. 그 절점과 사면체 수로 메모리 모형이 풀이의 최대 메모리를
주고, 한도를 넘는 실행은 `reason` `memory`의 `CAD_RESULT_LIMIT`으로 거부합니다. `params`는 `{"reason", "values", "limit"}`(`values`는 모형의 MB, `limit`은 MB 한도)이며, 버전 10 10절이 과도
실행의 이력을 거부하는(`reason` `solve`나 `record`) 자리입니다. 코드가 단계를 알려 줍니다. 메시 전은
`CAD_MESH_LIMIT`, 메시 뒤는 `CAD_RESULT_LIMIT`입니다.

**지원 범위.** 문서 하나 `cad_support.md`(EN과 KO)에 버전 4부터 12까지가 만들고 푸는 것을 적습니다. 피처와
그 한도, 조건과 스터디 종류, 기본값을 포함한 크기·메모리·시간 한도, 그리고 안 된다고 알려진 것(예를 들어
값이 스케치를 깨뜨리는 훑기)입니다. 풀이 부분이 작업기 부분과 함께 쓰고, 읽기와 실행의 한도는 그곳에 링크합니다.

## 9. 실행

**훑기 실행**은 버전 10 10절의 작업이며, 훑기의 ID를 `study`로 주어 시작합니다. 첫 점 전에 문서 검사와 훑기
자체 검사를 합니다. 그곳의 거부는 전처럼 실행을 거부합니다. 그다음 점마다 `values`의 순서로 돌립니다. 점의
문서, 버전 10과 11 9절의 바탕 스터디 검사(그 순서대로), 메시, 8절의 크기 검사, 풀이, 점의 요약입니다. **점
하나의 거부는 훑기를 멈추지 않습니다**. 그 점은 코드, 경로, params와 함께 적고 다음 점을 돌립니다. 훑기의
기록은 마지막 점이 끝나면 저장하며, 모든 점이 거부되어도 저장합니다.

**진행.** `GET /api/model3d/cad/runs/<run>`은 버전 10의 필드에 `point`(돌고 있는 점의 번호)와 `points`를
더합니다. `phase`, `interval`, `estimate_s`는 돌고 있는 점의 것입니다. Studio는 단계와 함께 "점 k / n"으로
보입니다.

**시간과 취소.** 점마다 스터디 실행의 시간 한도(기본 900 s)가 있습니다. 넘은 점은 `CAD_RUN_TIMEOUT`으로 적고
다음 점을 돌립니다. 훑기 전체에는 `points × 900 s` 말고 따로 한도가 없습니다. 취소는 훑기 전체에
작용합니다(점 하나만 취소하는 것은 없음). 돌고 있는 점을 끝내 버리고, 그 점과 뒤의 모든 점을
`{"value", "status": "cancelled"}`로 적습니다. 끝난 점은 상태가 `done`이나 `refused`인 점입니다(`CAD_RUN_TIMEOUT`의
시간 초과 포함). 기록은 끝난 점을 담아 저장하며, 끝난 점이 모두 거부된 점이어도 저장합니다. 끝난 점이 없으면 기록을
저장하지 않고 버전 10처럼 `CAD_RUN_CANCELLED`로 답합니다.

**한 점 돌리기.** `POST /api/model3d/cad/runs`는 점의 문서를 다른 문서처럼 받습니다.
`{doc: cadSweepPoint(doc, sweep, k), study}`(`study`는 훑기의 스터디)는 그 점을 장이 있는 보통 실행으로 돌립니다.

**두 실행 비교.** `compareCadRecords(a, b, {fields})`는 같은 스터디의 두 기록을 비교합니다. 현재 실행과 이전
실행이며, 결과 종류와 스터디 종류가 같아야 합니다(훑기 기록이면 같은 매개변수의 훑기 기록).

- 요약(10절): 둘 가운데 어느 쪽에든 있는 이름마다 `{name, a, b, difference}`. `difference`는 둘 다 있으면
  `b − a`, 아니면 `null`;
- `fields`가 참이면, 두 기록이 모두 maps를 두고 `mesh_key`가 같으며 메시도 같을 때(`field.nodes_m`과
  `field.tetrahedra`가 같음) 장 배열의 차. 배열마다 `b − a`이며, 기록이 담은 대로 절점별이나 사면체별입니다.
  메시 키는 같은 실행 환경(같은 프로세서 계열 포함) 안에서만 메시를 식별합니다. 커널, PLC, 설정, 메시 키가 같아도
  CPU 세대가 다르면 메시가 다를 수 있으므로(측정: TE4 h 0.5에서 Intel model 173과 207이 사면체 112 414개와
  112 363개, 값은 상대 4.9e-5 안, 갈라지는 지점은 아직 찾지 못함) 메시 자체도 비교합니다. 결정적 수치 경로는
  열린 항목입니다(14절). 메시가 같으면
  표면도 같은 정점을 같은 순서로 가지므로 Studio는 표면 차도 구할 수 있습니다.

종류가 다른 기록은 `params.reason` `kind`의 `CAD_COMPARE`로, 메시가 다른 기록의 장은 `reason` `mesh`로(그때
Studio는 요약 표만 보임), maps 없는 기록의 장은 `reason` `maps`로 거부합니다. 한 훑기의 두 점은 요약으로
비교합니다(훑기 기록은 장을 두지 않음).

## 10. 결과

**요약**은 기록의 `[name, value]` 쌍(value는 수)의 평평한 목록이며 아래 순서입니다. 모든 결과 종류가 주고,
훑기, 비교, 그래프, CSV가 함께 씁니다. Studio는 이 이름만 그래프 축으로 내놓습니다.
`cadRecordSummary(record)`가 요약을, `cadSummaryUnit(name)`이 이름의 단위를 줍니다. 이름은 부분을 `/`로 잇고,
ID는 문서의 것입니다. 단위는 이름의 **물리량 부분**의 것입니다. `bodies/<body>/<quantity>`이면 셋째
부분, 아니면 첫째 부분입니다(`conditions_w/<condition>`은 W, `reactions_n/<support>/x`는 N).

| 물리량 부분의 끝 | `_k` | `_w` | `_a` | `_v` | `_n` | `_mm` | `_pa` | `_j` | `_ohm` | `/x`, `/y`, `/z`, `/magnitude` |
|---|---|---|---|---|---|---|---|---|---|---|
| 단위 | K | W | A | V | N | mm | Pa | J | Ω | 물리량 부분의 것 |

| 기록 | 이름, 이 순서로 |
|---|---|
| `cad-steady-heat-v3`, 다른 모든 종류의 열 부분 | `maximum_k`, `minimum_k`(모든 바디 위); 열 조건마다 `conditions_w/<condition>`; 접촉 쌍마다 `interfaces_w/<tag>`; 바디마다 `bodies/<body>/minimum_k`와 `/maximum_k`; `balance_w`. 과도 풀이는 마지막 시각의 값(율은 마지막 구간) |
| `cad-electric-v1`, `cad-joule-v1`의 전기 부분 | 스터디에 volts가 다른 전위 조건이 정확히 둘이면 `resistance_ohm`; `power_w`; 전위 조건마다 `conditions_a/<condition>`; `interfaces_a/<tag>`; 전도 바디마다 `bodies/<body>/minimum_v`와 `/maximum_v` |
| `cad-structural-v1` | `max_displacement_mm`, `max_von_mises_pa`(모든 바디 위); `reactions_n/<support>/x`, `/y`, `/z`, `/magnitude`; `loads_n/<load>/x`, `/y`, `/z`; `overlaps_mm/<tag>`; `bodies/<body>/max_displacement_mm`, `/max_von_mises_pa`, `/min_principal_pa`, `/max_principal_pa`; `load_work_j`. `thermo_structural`이면 열 부분이 먼저, 줄 열 스터디면 그 앞에 전기 부분 |

`resistance_ohm`은 `(v₁ − v₂) / a₁`입니다. 조건 1은 두 전위 가운데 문서 순서로 앞선 것, v는 그 volts, `a₁`은
그 전류 `a`(버전 10 10절: 그 전극을 지나 고체로 들어가는 전류)입니다. 전류는 높은 전위에서 들어가므로
양수입니다.

**Studio와 서버에서 요약이 같도록 하는 규칙:**

- 순서: 조건은 문서 `conditions`의 순서(그 부분이 다루는 종류), 바디와 접촉 태그는 기록 키의 순서(바디는
  기록이 쓰는 대로 `new` 피처의 순서). `cad-joule-v1` 기록은 전기 부분 다음 열 부분, `thermo_structural`
  기록은 (줄 열 스터디면) 전기 부분, 열 부분, 구조 순서입니다. `load_time_s`는 요약 이름이 아닙니다.
- 과도 부분은 목록마다 마지막 항목을 줍니다. 온도는 마지막 시각, 율은 마지막 구간(`conditions_w`, 그리고
  접촉마다 `w` 목록에서 `interfaces_w`).
- 전기 부분에는 전도 바디만 나옵니다. 절연 바디에는 `minimum_v`와 `maximum_v`가 없습니다.
- 모델 전체 값은 바디 값들의 가장 큰(또는 가장 작은) 것이며 다른 계산은 없습니다. `magnitude`는 배정밀도에서
  그 순서로 계산한 `sqrt(x*x + y*y + z*z)`입니다(`Math.sqrt`, `math.sqrt`. 마지막 비트가 다를 수 있는
  `hypot`은 아님).
- 요약에는 NaN이나 무한대가 없습니다(전위의 NaN은 장에만). `-0`은 `0`으로 씁니다.

**기록 `cad-sweep-v1`.** `{"result", "run", "document", "study", "settings", "versions", "values"}`입니다.
`study`는 훑기의 ID, `settings`는 실행의 것(`h_mm`, `curve_tolerance_mm`), `versions`는 바탕 스터디 기록의
것입니다. `values`는 `{"parameter", "points"}`를 담습니다. `parameter`는 훑기가 쓴 그대로이고, `points`는
`values`의 순서로 값마다 항목 하나입니다.

- `{"value", "status": "done", "mesh_key", "mesh": {"nodes", "tetrahedra"}, "summary"}`. `summary`는 그 점
  기록의 요약이며 `[name, value]` 쌍입니다;
- `{"value", "status": "refused", "code", "path", "params"}`(`path`와 `params`는 거부가 준 대로, 없으면
  `null`);
- 훑기를 취소할 때 돌고 있던 점과 그 뒤의 모든 점은 `{"value", "status": "cancelled"}`.

훑기 기록은 장과 표면을 두지 않습니다. Studio는 점의 장을 보려면 그 점을 보통 실행으로 다시 돌립니다(9절).
메시가 같은지는 메시 키가 알려 줍니다.

**측정 비용.** 모든 실행 기록(버전 6부터 12)은 `measured`를 가질 수 있습니다. `{"elapsed_s", "phases", "max_rss_mb"}`이며, `phases`는 실행이 거친 단계(`mesh`, `electric`, `heat`, `structure`)마다 초, `max_rss_mb`는
풀이 자식 프로세스 자신의 최대 상주 메모리로, 끝에서 읽은 그 `/proc/self/status`의 `VmHWM`이며, Linux가
아닌 플랫폼에서는 `null`입니다. `RUSAGE_SELF`는 쓰지 않습니다. Linux는 `exec`를 거쳐 이전 주소 공간의 최고치를
넘기므로, 큰 서버가 띄운 자식은 서버의 최고치를 알립니다(아무것도 하지 않는 자식이 300 MB를 쥔 부모 아래에서
312.8 MB, 작은 부모 아래에서 12.8 MB를 알렸고, `VmHWM`은 둘 다 11 MB). 서버가 읽을 수 있는 자식 전체 값도
실행 하나의 것이 아닙니다. 훑기 기록의 `measured`는 `points`를
더합니다. 점마다 그런 항목 하나입니다. `measured`는 기록의 뜻에 들지 않습니다. 읽기는 있든 없든 받고,
`cadRecordView`와 비교는 무시하며, Studio는 보이기만 합니다. 같은 환경(같은 설치 패키지, 작업기, 프로세서
계열)에서 같은 설정으로 같은 문서를 두 번 돌리면 `run`과 `measured` 말고는 같은 기록이 나옵니다. 재현 검사가
빼는 필드는 이 둘입니다(기록은 다른 곳에 벽시계 시각을 담지 않음).

**내보내기.** Studio는 내보내기마다 파일로 내려받습니다.

- **문서.** 지금 Studio가 저장하는 대로(세션 파일이나 문서 JSON).
- **표.** Studio가 기록만으로 씁니다. 서버의 CSV 내보내기도 같은 바이트를 줍니다. `cadSummaryCsv(record)`:
  열 `name,value`, 요약 쌍마다 행 하나. `cadSweepCsv(record)`: 열 `value,status,code`와 그 뒤에 어느 점에든
  있는 요약 이름 모두(처음 나온 순서), 점마다 행 하나. `cadTimeSeriesCsv(record)`(과도 열 부분): 열 `time_s`,
  그다음 `conditions_w/<condition>`(그 행의 시각에 끝나는 구간의 율, 첫 행은 빈 칸)과 `bodies/<body>/minimum_k`,
  `/maximum_k`, `/stored_j`, 시각마다 행 하나. 바이트 순서 표시 없는 UTF-8, 쉼표 구분, 머리 행 하나, 모든
  행 뒤에 `\n`, RFC 4180 인용, 값이 없으면 빈 칸입니다. 수는 ECMAScript의 `Number::toString`이 쓰는 대로
  씁니다. 같은 double로 되읽히는 가장 짧은 자릿수이고, 10²¹보다 작은 정수는 소수부 없이, 지수는 앞의 0 없이
  씁니다(`100`, `0.1`, `1e-7`, `1.5e+21`). Python의 `repr`은 다르므로(`1e-07`, `100.0`) 서버가 바꿔 씁니다. 시험은
  글자를 비교하고, 인수 사례는 되읽은 수를 비교해도 됩니다.
- **서버 내보내기.** 모두 파일 본문을 `Content-Disposition` 파일 이름 `<model name>-<study ID or steady>.<extension>`과
  함께 답하며, 글자·숫자·`-`·`_`·`.`이 아닌 문자는 `_`로 바꿉니다.
  - `POST /api/model3d/cad/export/msh`에 `{record}`(maps 있는 기록) 또는 `{doc, study, h_mm, curve_tolerance_mm}`(실행처럼 먼저 메시);
  - `POST /api/model3d/cad/export/vtu`에 `{record, time_index}`;
  - `POST /api/model3d/cad/export/csv`에 `{record, table}`(`summary`, `sweep`, `time_series`);
  - `POST /api/model3d/cad/export/bundle`에 `{record}`.

  maps 없는 기록은 MSH와 VTU에서 `reason` `maps`의 `CAD_EXPORT`로 거부합니다. 거부된 내보내기 요청은 다른 CAD
  경로처럼 `{"ok": false, "code", "refused", "path"}`로 답합니다. `refused`는 영어 메시지이고, 요청의 필드에
  대한 `path`는 최상위에 둡니다(`/time_index`의 `CAD_SCHEMA`, 또는 `summary`, `sweep`, `time_series`가 아닌
  `table`에 대한 `/table`의 `CAD_SCHEMA`). 그 밖의 값(`reason`, `name` 등)은 `params`에 있고, 비면 생략합니다.

  `time_index`는 선택 항목입니다. 저장 시각이 있는 기록(과도 열, 또는 시간이 있는 줄)에서는 0부터 (저장
  시각 수 − 1)까지의 정수이며 음수 색인은 없고(`-1`도 거부), 그 저장 시각의 VTU 하나를 고릅니다. 주지 않으면
  `fields_<k>.vtu`(k는 0부터, 자리 채움 없음: `fields_0.vtu`, `fields_10.vtu`)와, timestep이 그 기록의 저장
  시각(초)인 `fields.pvd`를 담은 ZIP 하나로 답합니다. 저장 시각이 없는 기록에서는 `-1`만이며, 주지 않으면
  `-1`입니다. 그 밖의 `time_index`(정수 아님, 범위 밖, 저장 시각이 없는 기록에 `-1`이 아닌 값)는
  `/time_index`에서 `CAD_SCHEMA`로 거부합니다(새 reason 없음).

  모든 내보내기 경로의 요청 본문은 최대 256 MiB이며, 넘으면 HTTP 413으로 답합니다. 먼저 `Content-Length`로,
  본문이 들어오는 동안에도 다시 검사합니다. 이는 문서 요청 한도(128 KiB 더하기 20 MiB)와 별개입니다. 그보다 큰
  기록은 서버로 내보낼 수 없고, Studio가 직접 쓰는 CSV 표만 남습니다.
- **메시(MSH).** `write_cad_msh`가 기록의 장에서 `meshine.write_msh`로 Gmsh MSH 4.1 ASCII를 씁니다. 좌표는
  미터이고 각각 double의 Python `repr`로 씁니다(같은 double로 되읽힘). `$PhysicalNames`는 먼저 차원 2의 면
  그룹을 `field.boundary_faces` 순서로 1부터 m까지 번호를 매기고 면 참조로 이름을 붙여 적고, 그다음 차원 3의
  부피 그룹을 `field.region_names` 순서로 1부터 n까지 번호를 매기고 바디 ID로 이름을 붙여 적습니다. 그룹마다
  엔티티 하나이고 그 태그는 그룹 번호입니다. 요소 블록은 면이 먼저, 그다음 부피이므로 사면체는 바디별로
  묶여(바디 순서로, 바디 안에서는 기록의 순서로) 되돌아옵니다. 사면체와 경계 삼각형만 씁니다. 접촉은 그룹으로
  쓰지 않고(그 면은 메시 안쪽에 있고 장에 목록이 없음), 떨어진 쌍은 한 점의 두 절점을 그대로 둡니다.
  `meshine.write_msh`가 거부하는 이름(UTF-8로 128바이트 초과, 또는 큰따옴표·NUL·줄바꿈 포함)은 `reason` `name`과
  `params.name`의 `CAD_EXPORT`로 거부합니다. `gmshio.read_msh`로 다시 읽으면 같은 절점, 사면체(그 묶음을
  빼고), 영역, 경계 면이 나옵니다.
- **결과(VTU).** `simcase.export`의 `export_cad_record(record, output, *, time_index=None)`는 선택 extra
  `simcase[export]`(meshio)로 쓰며, 언제나 라우트가 답하는 것과 같은 바이트를 `output`에 씁니다. `None`은
  라우트에서 `time_index`를 생략한 것과 같고, 정수는 라우트와 같은 범위 규칙입니다. 저장 시각이 있는 과도 열이나
  줄 기록에 `time_index=None`이면 ZIP(저장 시각마다 `fields_<k>.vtu` 하나와, timestep이 저장 시각(초)인
  ParaView 모음 `fields.pvd`. 전위는 모든 프레임에 되풀이)을 씁니다. 과도 열이나 줄 기록에는
  `export_cad_time_series(record, output_dir)`가 저장 시각마다 `<name>_<k>.vtu` 하나(k는 0부터, 자리 채움
  없음)와 ParaView 모음 `<name>.pvd`를 디렉터리에 씁니다. ZIP을 풀면 `export_cad_time_series`가 기본 이름
  `fields`로 쓰는 파일과 바이트 단위로 같습니다. `output`은 시계열이면 `.zip`, 아니면 `.vtu`로 끝나며(대소문자
  무관), 아니면 `ValueError`입니다(`write_cad_msh`의 `.msh`와 같이 인자 오류이고 거부가 아님). 이미 있는
  `output`은 `FileExistsError`입니다. 라우트 규칙 밖의 `time_index`(`bool`, `1.0`이나 `"0"` 같은 정수 아닌 값,
  저장 시각이 있는 기록의 음수 색인 포함)는 `CAD_SCHEMA`와 `params` `{"path": "/time_index"}`의
  `simcase.export.Refused`(`code`와 `params`가 있는 `ValueError`)를 내며 아무것도 쓰지 않고, 라우트는 위와 같이
  `path`를 최상위에 두어 답합니다. 검사 순서는 기록(CAD 기록이 아니거나 장이 없으면 `ValueError`), `time_index`, 접미사,
  이미 있는 파일입니다.
  `thermo_structural` 기록은 VTU 하나(그 하중 온도)를 씁니다. 인코딩: meshio 5가 `binary=True`와 `compression="zlib"`으로 쓰는 VTK XML
  UnstructuredGrid이며, 자료는 본문 안에 base64로, `UInt32` 머리, `LittleEndian`입니다(meshio 5는 `header_type` 속성을 쓰지 않으므로 읽는 쪽은 VTK 기본값
  `UInt32`로 읽습니다). 배열은 기록의 64비트
  값을 바꾸지 않고 쓰며, `simcase.export`처럼 물리량 등록부에서 가져온 FieldData 블록 `units`와
  `conventions`를 둡니다.

  | 기록 필드 | VTU 배열 | 종류 | 단위(등록부 문자열, 그대로 씀) |
  |---|---|---|---|
  | `temperature_k` | `temperature` | 점 | `K` |
  | `potential_v` | `electric_potential` | 점(절연 바디만의 절점에서 NaN) | `V` |
  | `displacement_m` | `displacement` | 점, 성분 3 | `m` |
  | `current_density_a_m2` | `current_density` | 셀, 성분 3 | `A/m^2` |
  | `von_mises_pa` | `von_mises_stress` | 셀 | `Pa` |
  | `principal_stress_pa` | `principal_stress_1`, `principal_stress_2`, `principal_stress_3` | 셀, 하나씩, 내림차순 | `Pa` |
  | `regions` | `regions` | 셀, 정수, `field.region_names`의 번호 | 없음(`units`에 없음) |

  주응력 셋은 2D 내보내기가 `stress`에서 `stress_xx`를 쓰듯 등록부 `stress`의 단위를 씁니다. `conventions`는
  `principal_stress_1`이 가장 큰 것이라고 적습니다. `regions`는 단위가 없어 `units`에서 뺍니다. meshio가 없으면
  `reason` `meshio`의 `CAD_EXPORT`로 거부합니다.
- **재현 꾸러미.** `manifest.json`, `document.json`, `record.json`의 ZIP입니다. `document.json`은 기록의 문서를
  공백 없는 UTF-8 JSON으로, 키는 작성기 순서로 쓴 것(`JSON.stringify`가 주는 바이트)이고, `document_sha256`은
  바로 그 바이트의 SHA-256입니다. manifest는 `{"format": "openphysics-cad-run", "version": 1, "result", "study", "settings", "mesh_key", "versions", "document_sha256"}`를 담고, `versions`는 기록의 것과 작업기
  빌드입니다. 같은 환경에서 그 설정으로 문서를 돌리면 `run`과 `measured` 말고는 기록이 다시 나옵니다.

읽기는 `cad-sweep-v1` 기록의 모든 단계에서 이 절이 적지 않은 필드를 거부합니다.

## 11. 거부 코드

버전 11의 코드가 적용됩니다. 새 코드와 바뀐 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_COMPARE` | 요청대로 비교할 수 없는 두 기록. `params.reason`은 `kind`, `mesh`, `maps` |
| `CAD_EXPORT` | 쓸 수 없는 내보내기. `params.reason`은 `meshio`(선택 extra `simcase[export]`가 설치되지 않음), `maps`(maps 없는 기록), `name`(`params.name`과 함께, MSH 작성기가 거부하는 이름) |
| `CAD_MESH_LIMIT` | 보정 추정에서 오는 `reason` `memory`에도 씀(8절) |
| `CAD_RESULT_LIMIT` | 메시에서 오는 `reason` `memory`에도 씀(8절) |
| `CAD_FEATURE_IN_USE` | 훑기가 가리키는 것에도 씀(7절), 치수 구속이면 `dimension`, 바디면 `body` |
| `CAD_RUN_CANCELLED` | 끝난 점 없이 취소된 훑기(9절) |

## 12. 호환성과 배포

- **읽기.** 읽기는 버전 1–12를 받습니다. 버전 11 파일은 먼저 버전 11 문법으로 검사하고, 그다음 버전만 12가
  됩니다.
- **저장**은 버전 12를 씁니다. 버전 10과 11 기록은 뜻을 유지하고, 그 읽기는 버전 10부터 12까지의 문서
  (`cad-structural-v1`은 11부터 12)와 선택 항목 `measured`를 받습니다.
- **이전 Studio 빌드**는 버전 11까지 읽고 버전 12를 `CAD_VERSION_NEWER`로 거부합니다.
- **작업기.** 프로토콜 8과 PLC는 바뀌지 않습니다. 점은 보통 문서입니다.
- **배포.** 작업기는 배포하지 않습니다. `tools/studio_cad/build.py`가 소스에서 만들며, 실행 파일 곁에
  제3자 고지(`<output>.notices.txt`, 또는 `openphysics-cad-worker --notices`)를 씁니다. 고지는
  `tools/studio_cad/build_worker_notices.py`가 고정된 SolidCraft의 Cargo 메타데이터에서 모든 라이선스 글과 함께
  만들고, CI에서 검사합니다. 2026-12-14 결정: 작업기 바이너리는 배포하지 않고 소스 빌드를 유지합니다(14절,
  Q13).

## 13. 부분별 몫

| 부분 | 맡는 곳 | 내놓는 것 |
|---|---|---|
| 스키마와 편집 | 버전 11과 같음 | Studio와 작업기의 버전 12 읽기, 검사, 저장; 올리기; 3, 5, 7절; `cadSweepPoint`; 10절의 기록 읽기(훑기, `measured`); `cadRecordSummary`, `cadSummaryUnit`, `compareCadRecords`, `cadSummaryCsv`, `cadSweepCsv`, `cadTimeSeriesCsv`; 훑기의 `cadRecordView`. 이 JavaScript 함수들이 기준입니다 |
| 작업기 | `document.rs` 밖의 `tools/studio_cad/` | 새 작업기 경로 없음(점은 보통 문서, 14절); 메시 전 시간 거부(메시용 재생에서 세는 F, 8절과 15절); 작업기 고지(`claude/cad6c-worker` a06c1cda: 생성기, `THIRD_PARTY_NOTICES`, `--notices`, 문서); 작업기를 배포하지 않으므로 설치본 점검 없음(12절); `cad_support.md`의 작업기 한도(목록마다 항목 128, 패턴 적용 256, 0.1에서 20바퀴의 나선, 단면 2에서 50의 로프트, 가져오기 repair gap 0.001 mm와 그 열린 항목, STEP 크기와 캐시) |
| 풀이 | `cad_study.py`, `cad_runs.py`, 내보내기 모듈 | 훑기 작업(순서대로 점, 진행, 점별 실패, 시간 한도, 취소, 메시 재사용); 같은 등록 고정 자료에서 스키마 부분의 것과 같은 Python의 점 문서, 요약, CSV; 보정 추정, 메모리 모형, 추정 경로; 메시 뒤 메모리 검사; `measured`; `write_cad_msh`, `export_cad_record`, `export_cad_time_series`, 꾸러미, 내보내기 경로; 작업기 부분과 함께 `cad_support.md` |
| Studio | 버전 11과 같음 | 훑기 편집기(매개변수 고르기; 오름차순으로 두고 같은 값은 거부; 유효숫자 6자리로 반올림하고 같아진 값은 거부하는 고른 간격과 로그 간격 도우미); 실행 전 추정; 훑기 진행("점 k / n"과 단계), 점별 거부와 취소된 점; 결과 표와, `cadSummaryUnit`의 단위로 값에 대한 아무 요약 이름의 그래프; 한 점을 실행으로 돌리기; 비교 화면(한 메시면 장과 표면 차, 아니면 요약 표); 내보내기 메뉴(내려받기); 거부 문구의 영어와 한국어 |
| 인수 | 6c단계 모음 | 구현 전에 등록하는 사례: 길이를 훑은 막대의 저항(정확, `R = L/(σA)`), 두께를 훑은 판의 열류(`∝ 1/t`), 길이와 Young 률을 훑은 막대의 늘음(`δ = FL/(EA)`), 전극 volts 훑기, 점 하나가 거부되는 훑기, 취소된 훑기, 독립적으로 되읽어 기록과 비트까지 비교하는 VTU, 같은 메시로 되읽히는 MSH, 모델을 자기 자신과 비교(모든 차 0), 한도 거부, `run`과 `measured` 말고는 같은 기록을 주는 재실행, 그리고 스키마 부분과 풀이 부분의 함수가 함께 통과하는 공유 고정 자료(기록에서 요약, 문서에서 훑기 점) |

## 14. 검토 질문과 답

첫 검토(답이 갈린 곳은 조정의 결정)에서 답한 것:

- **Q1 훑기의 시간과 취소.** 점마다 900 s(시간 초과는 거부된 점)이고 훑기 자체 한도는 없습니다. 취소는 끝난
  점(`done`이나 `refused`, 시간 초과 포함)을 남기고, 돌고 있던 점은 버리며, 그 점과 나머지를 `cancelled`로 적습니다. 끝난 점이 없으면 저장하지
  않습니다(9절).
- **Q2 측정 비용.** 기록의 뜻 밖인 따로 둔 `measured`. 풀이 자식이 자기 최대 메모리를 알리고, Linux가 아니면
  `null`이며, 같은 환경에는 프로세서 계열이 듭니다(10절).
- **Q3 비교와 표를 어디에 둘지.** Studio의 기록 모듈(기준). 서버의 요약, 훑기 점, CSV는 인수 부분이
  등록하는 고정 자료에서 그것과 같습니다.
- **Q4 MSH.** 기록에서(또는 문서를 메시한 뒤) `meshine.write_msh`로. 이름은 그것이 쓰는 대로이고 `/`는
  허용됩니다. 접촉은 쓰지 않습니다. 번호와 순서는 10절에 적었고, 거부되는 이름은 `reason` `name`의
  `CAD_EXPORT`입니다. Gmsh 자체를 거친 왕복은 여기서 시험하지 않습니다(시험 환경에 Gmsh 없음).
- **Q5 VTU 이름.** 등록부에서. 주응력은 physmat을 바꾸지 않고 `stress`의 단위를 쓰는 배열 셋으로. 함수 이름은
  `export_cad_record`와 `export_cad_time_series`이고, 인코딩은 10절에 정했습니다.
- **Q6 메모리.** 종류마다 `memory_mb = a + b × tetrahedra`, 풀이 부분이 맞춥니다. 기본 한도는 측정을 따릅니다(15절).
- **Q7 매개변수 종류.** 치수, 피처 필드, 재료 속성, 조건 값, 바디의 `heat_source_density`. `mesh_size`,
  `reference_kelvin`, 과도 스터디의 끝 시각은 다음 버전으로 둡니다.
- **Q8 값.** 오름차순, 서로 다름, 2개에서 16개. Studio는 정렬하고 알리며, 간격 도우미는 유효숫자 6자리로
  반올림합니다.
- **Q9 물리 매개변수의 메시 하나.** 허용합니다. 그때도 점마다 메시 전에 계산한 메시 키를 알립니다.
- **Q11 요약 이름.** 등록할 사례에 충분합니다. `resistance_ohm`의 부호를 정했습니다(10절).
- **장 비교.** 같은 메시에서만이며, 메시 키와 함께 절점과 사면체 배열도 비교합니다. 그러면 표면도 정점마다
  맞습니다.

- **Q10 작업기.** 따로 경로가 없습니다. 작업기는 상태 없이 문서마다 처음부터 다시 만들고(데워진 뒤 시작 약
  3 ms, 문서 읽기 수 ms), 시간은 커널 빌드(판 0.3 s, NIST 가져오기 3.5 s, 20바퀴 나선 약 1 s)이며, 고정된
  커널에는 증분 경로가 없고, 점을 병렬로 재생해도 안전합니다(슬롯 정책은 풀이 부분의 몫).
- **훑기 값의 거부.** 5절대로: 목록은 `/values`에서, 순서가 어긋난 값은 `/values/<k>`에서 `CAD_SCHEMA`;
  필드 범위는 `/values/<k>`에서; 없는 대상은 `/parameter` 아래 그 키에서 `CAD_ID_UNKNOWN`.
- **메모리.** 모형, 계수, 측정은 15절의 풀이 부분 노트에, 검사 순서·설정·한도에 닿는 경로는 8절에 있습니다.

2026-12-14 결정:

- **Q13 작업기 배포.** 작업기 바이너리는 배포하지 않고, 고지와 함께 소스 빌드를 유지합니다(12절).
- **반올림 바닥(버전 11 14절).** 넣지 않습니다. RF8은 마땅히 줄 결과로 등록된 채 둡니다.

열린 것:

- **Q12 넘겨받은 열린 항목.** 메시 키의 프로세서 의존: 메시 키는 같은 실행 환경(같은 프로세서 계열
  포함) 안에서만 메시를 식별하며, 커널, PLC, 설정, 메시 키가 같아도 CPU 세대가 다르면 메시가 다를 수
  있습니다(TE4 h 0.5에서 Intel model 173과 207: 사면체 112 414개와 112 363개, 값은 상대 4.9e-5 안, 갈라지는
  지점은 아직 찾지 못함). 결정적 수치 경로는 그 지점을 찾은 뒤 판단합니다. 6a단계 질문도 열린 채로 둡니다.

## 15. 구현 노트

부분들이 착지하면서 스키마, 작업기, 풀이, Studio 순서로 더합니다.

- **읽기와 편집.** `workspace-cad-schema.mjs`의 `readCadDocument`와 작업기의
  `tools/studio_cad/document.rs`는 버전 1에서 12까지 읽습니다. `sweep`은 새 스터디 종류이므로 11에서의
  올림은 버전만 바꿉니다. 훑기의 값은 훑기를 뺀 문서 사본에 `cadSweepPoint`로 값을 하나씩 써 넣어 검증하며,
  훑는 필드에서 난 오류는 그 필드의 코드로 `/values/<k>`에 알립니다. 두 읽개는
  `test_a_version_12_document_reads_alike`의 20 경우에서 같은 결과나 거부를 냅니다. 훑기가 가리키는 대상의
  삭제는 `CAD_FEATURE_IN_USE`로 거부합니다: 피처, 스케치 치수, 재료, 조건, 바디 설정 항목, 기준 스터디이며,
  훑는 조건의 마지막 면을 지워도 조건은 남습니다. 단위를 바꾸면 길이 값을 환산합니다(`cadSweepIsLength`).
  `measured`가 있는 기록은 그 블록을 떼어 놓고 읽습니다.
- **요약, 비교, 표.** `workspace-cad-summary.mjs`는 `cadRecordSummary`, `cadSummaryUnit`,
  `compareCadRecords`, `cadSummaryCsv`, `cadSweepCsv`, `cadTimeSeriesCsv`, `isCadSweepRecord`를 내보내며,
  `tests/simcase/studio_cad_v12_summary.cjs`에서 만든 기록으로 시험합니다. 풀이 부분의 훑기 기록과 인수 부분이 등록하는
  Python 쌍둥이에 대한 시험은 그것들이 들어오면 잇습니다.
- **시간 한도 F.** F는 작업기가 메시용 재생에서만 셉니다. `hole`이나 `pattern`(모든 종류, 대칭
  포함)의 불리언 직전마다, 작업기는 그 불리언이 적용하는 도구들의 해석적 곡면(원통, 원뿔, 구, 원환 위의 면)을
  F에 더합니다: 구멍은 스케치 점마다 도구 하나, 패턴(대칭 포함)은 반복하는 모든 피처의 모든 사본의 도구입니다.
  구멍은 적용될 때 세므로 패턴된 구멍은 원본을 한 번 셉니다. 구멍이 아닌 패턴된 피처는 사본만 셉니다. 패턴되지 않은 돌출, 회전, 스윕, 로프트의 면과 어디에 있든 자유 곡면은 세지 않습니다.
  F가 400을 넘으면 재생은 그 자리에서, 불리언 전에 멈추고, 모델은 경로 없이 `CAD_MESH_LIMIT`, `params`
  `{"reason": "time", "estimate": F, "limit": 400}`로 거부됩니다. 메시용이 아닌 재생은 아무것도 세지
  않습니다. 예: 점 16개의 관통 구멍을 25번 패턴하면 F = 16 + 24 × 16 = 400이고 메시됩니다. 점 하나의 구멍을
  하나 더하면 401이 되어 거부됩니다. 한계: F = 400 사례의 메시용 재생은 한 시험 기계에서 15.8–16.0 s, 다른
  기계에서 12.2 s로 작업기의 20 s 시간 초과까지 여유가 작습니다. 느린 기계에서는 F ≤ 400인 모델도
  `CAD_WORKER` `timeout`으로 끝날 수 있습니다. 7c단계부터 메시용 재생은 MiB당 3 s를 더한 30 s를 기다립니다([7c단계
  3.6절](cad_stage7c.md#36-메시용-재생은-30-s를-기다림)). 8단계부터는 60 s입니다. CI에서 이 사례는 한 번 21.7 s가 걸렸고, 한 번 20 s 시간
  초과로 끝났으며, macOS에서 21.8 s가 걸렸습니다. Windows는 재지 않았습니다.
- **바로잡음(7b 단계, 계약 버전 14 9절).** 아래 모형은 조밀한 바디에서 직접 풀이기의 채움을 적게 셉니다.
  사면체 354 692개의 10 mm 정육면체 전기 실행에서 모형의 1302 MB에 견주어 상주 최대 2302 MB(1.77배)를 쟀습니다.
  7b 단계부터 모든 풀이는 메모리 상한 아래에서 돌며(버전 14 9절)
  `CAD_RESULT_LIMIT` `memory`로 거부합니다. 아래 문턱은 여전히 풀기 전에 거부합니다. 추정은 조언으로만(`memory_advice_mb`, 버전 14 9절) 아래 모형과 풀이기 경로마다의 항
  가운데 큰 것을 보여 줍니다. 직접 경로(SuperLU)에서는 `145 + 3.0 × T / 1000 + 14 × F / 10⁶` MB이고, 인자의 항목
  수는 메시 뒤에 `F = c × n^1.65`로 예측합니다(n은 자유 미지수, c는 전기 1.80, 구조 1.62이며, 각각 잰 가운데
  가장 조밀한 바디로 정해 잰 모든 실행이 예측의 0.95 이하가 되게 합니다. 전기는 10 mm 정육면체로, 1.80은 잰
  `F / n^1.65`의 최댓값 1.708을 0.95로 나눈 값이며, 4:2:1 판과 40:1 막대는 그 아래입니다. 구조는 한 모서리를 고정한
  18 × 18 × 5 mm 슬래브로 정합니다. galerkin이 직접 분해하는 가장 조밀한 바디입니다(지지가 닿는 거리가 3.5를 조금
  넘음. 정육면체는 그 거리가 많아야 √3이어서 공액 기울기로 풉니다). 1.62는 h 0.7–0.32 mm(자유 미지수
  17 361–144 000개, 커밋 77c0695c5)에서 잰 `F / n^1.65`의 최댓값 1.531을 0.95로 나눈 값이며, 판과 막대는 그
  아래입니다. 슬래브에서 직접 항은 잰 최대의 1.20–1.58배(최대/항 0.63–0.83)이고, h 0.29 mm 실행은
  `CAD_RUN_TIMEOUT`으로 끝났습니다). 구조의 공액 기울기 경로에서는
  `145 + 7.0 × T / 1000` MB입니다. 정육면체에서 직접 항은 잰 최대의 1.33–1.52배(최대/항 0.66–0.75), 공액 기울기
  항은 1.12–1.18배(0.85–0.89)입니다. 경로별 항의 입력: 추정 경로는 메시 전에 답하므로(메시 캐시를
  읽지 않음) 메시 전의 꼴만 계산합니다. 메시로부터 답하는 경로라면 실제 T와 n과 galerkin이 택하는 경로를 쓰겠지만,
  아직 그런 경로는 없습니다. 메시 전에는 T와 N이 아래 메모리 모형의 것(예상 수의 1.86배, N = 0.35 T)이며, 고정된 절점을
  아직 모르므로 n은 전기에서 N, 구조에서 3N으로 위를 잡습니다. 구조 경로는 3N ≤ 10 000이면 직접으로 봅니다. 그
  위에서는 galerkin이 직접 분해하는지가 메시 전에 모르는 지지의 닿는 거리에 달려 있으므로, 추정은 직접 항과 공액
  기울기 항 가운데 큰 것을 보여 줍니다. 이는 galerkin이 공액 기울기로 푸는 바디의 조언을 크게 잡습니다. 지지의 닿는
  거리는 PLC에서 계산하지 않습니다.
- **바로잡음(7d 단계): 정육면체의 구조 채움.** 위에서 슬래브로 정한 구조 채움은 정육면체를 적게 셉니다. 10 mm
  정육면체에서 직접 경로를 강제해 잰 `F / n^1.65`는 자유 미지수 약 16 000, 32 000, 44 000, 62 000,
  97 000개에서 1.98, 2.01, 2.08, 2.13, 2.31로 n과 함께 오릅니다(탄성 분해를 다시 써도 같음). 직접 항은 h 0.36 mm에서
  상주 최대보다 1.05배(2415 MB에 대해 2291), h 0.31 mm에서 1.19배(5350 MB에 대해 4512) 모자랐고, 잰 F로는 항의
  나머지가 최대를 그 항의 0.87 이하로 지켰습니다. 그래서 7d 단계부터 구조 채움은
  `F = max(1.62 × n^1.65, 0.94 × n^1.733, 0.49 × n^1.789)`입니다. 0.94는 정육면체와 슬래브에 걸친 잰 `F / n^1.733`의
  최댓값(0.891, 약 97 000의 정육면체)을 전과 같은 여유 0.95로 나눈 값이며, 지수는 정육면체 다섯 점의 맞춤(0.867 ×
  n^1.733)입니다. 0.49는 정육면체의 큰 세 점의 맞춤(0.465 × n^1.789)을 0.95로 나눈 값으로, 잰 범위 너머에서 채움이 더
  가파르게 오르는 것을 예측이 따르게 합니다. 셋 가운데 가장 큰 것은 앞의 모든 값을 지키며, 잰 모든 실행(슬래브와
  정육면체)을 예측의 0.95 이하에 둡니다. 잰 범위는 정육면체에서 자유 미지수 약 16 000–97 000개, 슬래브에서
  17 361–144 000개이며, 그 너머의 채움은 외삽입니다. 지수를 1.65로 고정하면 계수가 n과 함께 계속 올라야 합니다(여유를
  두면 97 000에서 2.44, 경향으로는 200 000에서 약 2.5). 이
  항은 여전히 조언입니다. 아무것도 거부하지 않으며, 정육면체는 여전히 공액 기울기로 풀므로(닿는 거리가 많아야 √3),
  직접 항은 추정이 경로를 가릴 수 없는 곳(3N이 10 000보다 큼. 그곳의 조언은 직접 항과 공액 기울기 항 가운데 큰 것)이나
  직접 경로로 물러설 때만 드러납니다. 오늘 영향을 받는 것은 직접 경로와 그 조언의 최댓값뿐입니다.
- **메모리 모형.** 커널 400c9e5d, Intel 프로세서(model 173, 2.30 GHz)에서 쟀습니다. 판, 원통,
  쌓은 접합(h 2, 1, 0.5 mm), 보(h 4, 2, 1 mm), 바이메탈 띠(h 2, 1, 0.5 mm) 각각을 정상 열, 과도 열(10걸음),
  전기, 구조(body3의 start 면 고정)로, 그리고 보와 띠는 x = 0 면을 고정한 외팔보로도: 66 실행이며 실행마다
  `RUSAGE_CHILDREN`으로 읽은 실행의 최대 상주 메모리입니다(풀이 자식 자신의 최고치 이상이므로 맞춘 모형은
  상한)(열과 전기는 main 6664fb8f, 구조는 지지 검사 수정 14b70379 뒤;
  `tests/simcase/data/cad_memory_calibration.json`). 메시는 예상 사면체의 0.789배에서 1.854배를, 사면체당
  절점은 0.205에서 0.343을 주었습니다. T를 사면체, N을 절점으로 한 MB 단위: `145 + k × T / 1000`이며(서버가 쓰는 바탕값
  `cad_limits.BASE_MB`. 기울기는 바탕값 115 MB 위에서 맞추었으므로 모형은 그 맞춤보다 30 MB 위), k는 정상
  열 1.851, 과도 열 2.493, 전기 3.262(줄 스터디는 전기 부분과 열 부분 가운데 큰 쪽), 구조 9.061(열-구조
  스터디는 열 부분과 구조 가운데 큰 쪽)입니다. 과도 열 풀이는 보정한 10걸음을 넘는 이력에
  `8e-6 × max(0, steps − 10) × N`을 더합니다. 각 k는 사면체 5000개를 넘는 실행에서 첫 기저 115 MB로 잰
  기울기의 최댓값을 올림한 것이고, 66 실행 모두 모형 이하입니다. 기저는 145 MB입니다. CI 러너(AMD EPYC
  9V74)에서는 모든 실행이 Intel 프로세서보다 17에서 22 MB 많았고, 가장 작은 실행이 138.5에서 141.2 MB(Intel은
  115에서 121), 사례 LM4의 h 0.5 mm 4분의 1 관은 정상 열로 177.8 MB로 기저 115의 모형 177.7 MB를
  넘었습니다(PR 709의 CI). 기저는 가장 작은 실행의 최댓값을 5 MB 단위로 올림한 것입니다. 구조 k는 galerkin의 두 경로(공액 기울기, 그리고 지지가 3.5보다
  멀리 닿는 두 외팔보의 직접 분해)를 덮습니다. 직접 경로의 더 촘촘한 모형은 재지 않았습니다. 측정의 한계:
  직접 경로는 두 외팔보에서만, 한 프로세서와 Linux에서만 보았습니다. 메시 전에는 T가 예상 수의 1.86배(한 메시에서 한 번
  푸는 1차 구조는 1.2배, 버전 16 21.2절), N이 0.35 T이고, 메시 뒤에는 실제 T와 N을 씁니다. 기본 한도는 8192 MB입니다(버전 16 31절부터는 컴퓨터 메모리의 4분의 3).
- **시간 모형.** 추정 경로의 `time_s`는 실행의 예상 벽시계 시간(s)이며, T를 사면체로 하여 실행의
  풀이들에 걸쳐 `2.2 + Σ k × T / 1000`입니다. k는 정상 열 0.169(버전 16부터 0.298, 그 15.6절), 과도 열(10걸음) 0.370,
  전기 0.281, 구조 0.282(0.379)이고, 과도 열 풀이는 10을 넘는 걸음마다 `0.001 × T / 1000`을 더합니다. 메시 전에는 T가
  예상 수의 1.86배이고, 한 메시에서 한 번 푸는 스터디면 1.2배입니다(버전 16 21.2절). 이 값은 추정일 뿐입니다: 실행은 메시용 재생 중 작업기의 F > 400 한도(8절)와 900 s
  스터디 한도로 시간 거부되며, 이 값으로는 거부되지 않습니다. 메모리 모형과 같이(가장 큰 비율을 소수 셋째
  자리에서 올림) 맞췄습니다: 기준값과 k는 같은 66 실행에서(새 프로세스 하나에서 재생, 메시, 풀이의 벽시계
  시간. 기준값은 사면체 1100개 미만 실행의 최댓값으로 1.8–2.2 s. 구조 k는 외팔보의 값으로 다른 구조 실행의
  0.222보다 큼), 걸음 항은 메시 셋에서 40걸음과 100걸음 실행으로(10걸음 실행 대비 사면체 1000개·걸음당
  0.00052–0.00093), 풀이 합은 줄 열과 열-구조 실행에서 확인했고 실제는 그 0.56–0.67이었습니다. 78 실행 모두
  모형 이하입니다(`tests/simcase/data/cad_time_calibration.json`, 커밋 2484fdec9). 사면체 112 414개나
  100걸음 위, 다른 프로세서에서는 재지 않았습니다.
- **예상 수의 표면 등급화 항(7c단계 3.1절).** `6.3 × V / h³ + K × G`의 `K`: G 한 단위당 사면체 20개. X3의
  h 8–20에서 메시 초과분은 G의 26.9–29.1배입니다. 20이면 위의 보정 메시 15개가 (MQ4 이전 커널에서) 예상 수의 0.79–1.85배에 그대로
  있으므로 K는 배율을 올리지 않습니다. 배율을 1.86으로 올린 것은 MQ4 메셔 커널입니다(위 메모리 모형). 등록 모음 전체에 대한 덮음 규칙은 아직 적용하지 않습니다. 적용하면 거친 일반
  상자 둘(등급화 없이 2.21배와 2.24배) 때문에 배율이 약 2.36으로 오릅니다. h 2의 H4도 배율을 넘고(1.92배),
  메시 12개는 0.70배 아래로 떨어집니다(7c단계 3.1절). `mesh_size` 면이 있으면 몸체마다 자기 팔진트리 초과분과
  `K × G_b` 가운데 큰 쪽을 더합니다.
