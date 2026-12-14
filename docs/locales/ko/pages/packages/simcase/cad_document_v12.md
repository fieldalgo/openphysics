# CAD 문서 버전 12: 매개변수 훑기, 비교, 내보내기

[English](../../../../../packages/simcase/cad_document_v12.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 11](cad_document_v11.md) · [버전 10](cad_document_v10.md)

**상태: 계획된 계약(검토용 초안).** 이 문서는 Studio CAD 6단계의 셋째 부분(6c)의 계약입니다. 한 스터디를
모델의 매개변수 하나의 여러 값으로 돌리기, 두 실행 비교, 메시와 결과 내보내기, 실행 전에 아는 크기 한도,
배포물의 고지와 점검을 다룹니다. Studio와 CAD 작업기는 아직 버전 12를 읽거나 쓰지 않습니다. 13절의 갈래가
구현하고, 인수 사례는 갈래와 따로 등록합니다. 나중에 계약을 고칠 수 있습니다. 고치는 변경은 이 문서와 영어
문서, 영향을 받는 시험을 함께 고칩니다.

버전 12는 [버전 11](cad_document_v11.md)을 넓힙니다. 이 문서가 다시 적지 않은 규칙은 버전 11의 해당 절이
그대로 적용되고, 그것을 거쳐 버전 10부터 4까지 적용됩니다. 버전 12가 더하는 것:

- 스터디 종류 하나, `sweep`: 문서의 스터디 하나(또는 정상 열 실행)를 **매개변수** 하나의 값마다 한 번씩
  돌립니다. 매개변수는 스케치 치수, 피처의 수치 필드, 재료 속성, 조건 값 가운데 하나이고 값은 2개에서
  16개입니다;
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
  | `condition` | `condition`, `key` | 조건 종류의 값 필드(`displacement` 성분은 그 조건에 있을 때만) |

  문서에 없는 이름은 `/studies/<i>/parameter/<key>`에서 `CAD_ID_UNKNOWN`이고, 대상이 받지 않는 키는 그곳에서
  `CAD_SCHEMA`입니다.
- `values`는 서로 다른 수 2개에서 16개를 점을 돌릴 순서로 담습니다(정렬하지 않음). 각 값은 그 값을 쓸 필드의 범위로 검사하며
  (`/studies/<i>/values/<k>`에서 그 필드의 문구로 `CAD_RANGE`), `count` 값은 정수여야 합니다. 값이 올바른
  모델을 주는지(풀리는 스케치, 한도 안의 패턴, 확정되는 면)는 읽기가 아니라 그 점을 돌릴 때 정합니다.
- 훑기도 문서의 스터디 16개에 셉니다.

**점**은 매개변수의 필드에 값 하나를 쓰고 다른 모든 키는 그대로 둔(훑기 항목 포함) 문서입니다.
`cadSweepPoint(doc, sweep, k)`가 점 `k`를 줍니다. 서버도 같은 문서를 씁니다(15절).

## 6. 조건

버전 11의 6절이 그대로 적용됩니다.

## 7. 편집 연산과 실행 취소

버전 11의 7절이 적용됩니다. `addStudy`와 `editStudy`는 종류 `sweep`과 그 키를 받으며, 종류가 바뀌면 새
종류가 받지 않는 것을 버립니다. 훑기가 가리키는 것(그 스터디, 매개변수의 피처·스케치·치수 구속, 재료, 조건)을
지울 연산은 그 항목의 경로에서 `CAD_FEATURE_IN_USE`로 거부합니다. `params`는 버전 11처럼 항목을
가리킵니다(`{study, dependents}`, `{feature, dependents}`, `{material, dependents}`,
`{condition, dependents}`, 또는 치수 구속이면 `dimension`이 `<sketch>/<constraint>`인 `{dimension, dependents}`).
`dependents`는 문서 순서의 훑기입니다. 조건의 면을 빼더라도 훑기가 가리키는 동안은 면이 없어도 그 조건을
남깁니다. 단위를 바꾸면 3절의 훑기 값이 바뀝니다.

## 8. 메시와 한도

점마다 버전 11이 실행을 메시하듯 메시합니다. 재생, PLC, 메시, 그리고 그 점의 메시 키입니다. 형상이 바뀌지
않는 점(`material`이나 `condition` 매개변수)은 다른 점과 메시 키가 같습니다. 서버는 한 번 메시해 메시를 다시
써도 되며, 그때도 점마다 메시 키를 알립니다.

**메시 전.** 버전 6 8절의 예상 사면체 수는 등록된 사례에서 메시가 실제로 주는 수보다 2.5배에서 4.6배
작습니다. 버전 12는 그 추정을 `CAD_MESH_LIMIT`(`reason` `elements`나 `time`, 버전 6과 9)에 그대로 두고
**보정 추정**을 더합니다. 예상 사면체 수에 갈래 C가 등록 모음에서 맞춘 배율(메시 수와 예상 수 비의 최댓값,
15절에 적음)을 곱한 값, 그로부터의 절점 수, 그리고 C가 같은 방식으로 맞춘 스터디 종류별 모형에서 얻은 풀이의
예상 최대 메모리입니다. 보정 메모리가 실행 하나의 서버 메모리 한도를 넘는 실행은 메시 전에 `reason`
`memory`의 `CAD_MESH_LIMIT`으로 거부하며, `params`는 MB 단위의 `{"reason", "estimate", "limit"}`입니다. 추정
경로:

- `POST /api/model3d/cad/estimate`에 `{doc, study, h_mm, curve_tolerance_mm}`을 보내면 메시 전에
  `{tetrahedra, nodes, memory_mb, time_s, limits: {tetrahedra, memory_mb, time_s}}`(보정 값. 훑기에는
  `points`에 점마다 항목 하나), 또는 실행이 메시 전에 낼 거부를 답합니다. Studio는 실행을 시작하기 전에 이를
  보여 줍니다.

**메시 뒤, 풀이 전.** 정확한 검사는 메시로 합니다. 그 절점과 사면체 수로 메모리 모형이 풀이의 최대 메모리를
주고, 한도를 넘는 실행은 `reason` `memory`의 `CAD_RESULT_LIMIT`으로 거부합니다. `params`는 `{"reason", "values", "limit"}`(`values`는 모형의 MB)이며, 버전 10 10절이 과도 실행의 이력을 거부하는(`reason` `solve`나
`record`) 자리입니다.

**지원 범위.** 문서 하나 `cad_support.md`(EN과 KO)에 버전 4부터 12까지가 만들고 푸는 것을 적습니다. 피처와
그 한도, 조건과 스터디 종류, 기본값을 포함한 크기·메모리·시간 한도, 그리고 안 된다고 알려진 것(예를 들어
값이 스케치를 깨뜨리는 훑기)입니다. 갈래 C가 B와 함께 쓰고, 읽기와 실행의 한도는 그곳에 링크합니다.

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
다음 점을 돌립니다. 취소는 훑기 전체에 작용합니다(점 하나만 취소하는 것은 없음). 돌고 있는 점을 끝내고 버전
10처럼 기록을 저장하지 않습니다(`CAD_RUN_CANCELLED`). 훑기 전체에 따로 한도(예를 들어 3600 s)를 둘지는 14절
Q1입니다.

**두 실행 비교.** `compareCadRecords(a, b, {fields})`는 같은 스터디의 두 기록을 비교합니다. 현재 실행과 이전
실행이며, 결과 종류와 스터디 종류가 같아야 합니다(훑기 기록이면 같은 매개변수의 훑기 기록).

- 요약(10절): 둘 가운데 어느 쪽에든 있는 이름마다 `{name, a, b, difference}`. `difference`는 둘 다 있으면
  `b − a`, 아니면 `null`;
- `fields`가 참이면, 두 기록이 모두 maps를 두고 `mesh_key`가 같으며 절점과 사면체 수도 같을 때 장 배열의 차.
  배열마다 `b − a`이며, 기록이 담은 대로 절점별이나 사면체별입니다. 메시 키가 프로세서에 따라 달라지는지가
  아직 열려 있어서(버전 11 14절) 수도 함께 봅니다.

종류가 다른 기록은 `params.reason` `kind`의 `CAD_COMPARE`로, 메시가 다른 기록의 장은 `reason` `mesh`로(그때
Studio는 요약 표만 보임), maps 없는 기록의 장은 `reason` `maps`로 거부합니다. 한 훑기의 두 점은 요약으로
비교합니다(훑기 기록은 장을 두지 않음).

## 10. 결과

**요약**은 기록의 `[name, value]` 쌍(value는 수)의 평평한 목록이며 아래 순서입니다. 모든 결과 종류가 주고,
훑기, 비교, 그래프, CSV가 함께 씁니다. Studio는 이 이름만 그래프 축으로 내놓습니다. `cadRecordSummary(record)`가
줍니다. 이름은 부분을 `/`로 잇고, ID는 문서의 것이며, 마지막 부분은 기록의 키처럼 단위를 답니다(`_k`, `_w`,
`_a`, `_v`, `_n`, `_mm`, `_pa`, `_j`, `_ohm`).

| 기록 | 이름, 이 순서로 |
|---|---|
| `cad-steady-heat-v3`, 다른 모든 종류의 열 부분 | `maximum_k`, `minimum_k`(모든 바디 위); 열 조건마다 `conditions_w/<condition>`; 접촉 쌍마다 `interfaces_w/<tag>`; 바디마다 `bodies/<body>/minimum_k`와 `/maximum_k`; `balance_w`. 과도 풀이는 마지막 시각의 값(율은 마지막 구간) |
| `cad-electric-v1`, `cad-joule-v1`의 전기 부분 | 스터디에 volts가 다른 전위가 정확히 둘이면 `resistance_ohm`(`ΔV`를 첫째 전위를 지나는 전류로 나눔); `power_w`; 전위 조건마다 `conditions_a/<condition>`; `interfaces_a/<tag>`; 전도 바디마다 `bodies/<body>/minimum_v`와 `/maximum_v` |
| `cad-structural-v1` | `max_displacement_mm`, `max_von_mises_pa`(모든 바디 위); `reactions_n/<support>/x`, `/y`, `/z`, `/magnitude`; `loads_n/<load>/x`, `/y`, `/z`; `overlaps_mm/<tag>`; `bodies/<body>/max_displacement_mm`, `/max_von_mises_pa`, `/min_principal_pa`, `/max_principal_pa`; `load_work_j`. `thermo_structural`이면 열 부분이 먼저, 줄 열 스터디면 그 앞에 전기 부분 |

**기록 `cad-sweep-v1`.** `{"result", "run", "document", "study", "settings", "versions", "values"}`입니다.
`study`는 훑기의 ID, `settings`는 실행의 것(`h_mm`, `curve_tolerance_mm`), `versions`는 바탕 스터디 기록의
것입니다. `values`는 `{"parameter", "points"}`를 담습니다. `parameter`는 훑기가 쓴 그대로이고, `points`는
`values`의 순서로 값마다 항목 하나입니다.

- `{"value", "status": "done", "mesh_key", "mesh": {"nodes", "tetrahedra"}, "summary"}`. `summary`는 그 점
  기록의 요약이며 `[name, value]` 쌍입니다;
- `{"value", "status": "refused", "code", "path", "params"}`(`path`와 `params`는 거부가 준 대로, 없으면
  `null`).

훑기 기록은 장과 표면을 두지 않습니다. Studio는 점의 장을 보려면 그 점의 문서로 바탕 스터디를 보통 실행으로
다시 돌립니다. 메시가 같은지는 메시 키가 알려 줍니다.

**측정 비용.** 모든 실행 기록(버전 6부터 12)은 `measured`를 가질 수 있습니다. `{"elapsed_s", "phases", "max_rss_mb"}`이며, `phases`는 실행이 거친 단계(`mesh`, `electric`, `heat`, `structure`)마다 초, `max_rss_mb`는
풀이 자식 프로세스의 최대 상주 메모리(`ru_maxrss`)이고 플랫폼이 알려 주지 않으면 `null`입니다. 훑기 기록의
`measured`는 `points`를 더합니다. 점마다 그런 항목 하나입니다. `measured`는 기록의 뜻에 들지 않습니다. 읽기는
있든 없든 받고, `cadRecordView`와 비교는 무시하며, 같은 환경에서 같은 설정으로 같은 문서를 두 번 돌리면
`run`과 `measured` 말고는 같은 기록이 나옵니다. 재현 검사가 빼는 필드는 이 둘입니다(기록은 다른 곳에 벽시계
시각을 담지 않음).

**내보내기.** Studio는 내보내기마다 파일로 내려받습니다.

- **문서.** 지금 Studio가 저장하는 대로(세션 파일이나 문서 JSON).
- **표.** Studio가 기록만으로 씁니다. 서버의 `csv` 내보내기도 같은 바이트를 줍니다. `cadSummaryCsv(record)`:
  열 `name,value`, 요약 쌍마다 행 하나. `cadSweepCsv(record)`: 열 `value,status,code`와 그 뒤에 어느 점에든
  있는 요약 이름 모두(처음 나온 순서), 점마다 행 하나. `cadTimeSeriesCsv(record)`(과도 열 부분): 열 `time_s`,
  그다음 `conditions_w/<condition>`(그 행의 시각에 끝나는 구간의 율, 첫 행은 빈 칸)과 `bodies/<body>/minimum_k`,
  `/maximum_k`, `/stored_j`, 시각마다 행 하나. 바이트 순서 표시 없는 UTF-8, 쉼표 구분, 머리 행 하나, 모든
  행 뒤에 `\n`, RFC 4180 인용, 값이 없으면 빈 칸입니다. 수는 ECMAScript의 `Number::toString`이 쓰는 대로
  씁니다. 같은 double로 되읽히는 가장 짧은 자릿수이고, 10²¹보다 작은 정수는 소수부 없이 씁니다(`100`, `0.1`,
  `1e-7`, `1.5e+21`). 서버도 같은 글을 씁니다.
- **서버 내보내기.** `POST /api/model3d/cad/export`에 `{record, format, time_index}`를 보내면 파일 본문을
  `Content-Disposition` 파일 이름 `<model name>-<study>.<extension>`과 함께 답합니다. `format`은 `msh`, `vtu`,
  `csv`, `bundle`입니다. `msh`와 `vtu`는 maps 있는 기록이 필요합니다(아니면 `reason` `maps`의 `CAD_EXPORT`).
- **메시(`msh`).** `meshine.write_msh`가 쓰는 대로의 Gmsh MSH 4.1 ASCII이며, 기록 자신의 장에서 씁니다(메시
  다시 하지 않음). 좌표는 미터이고 정확히 되읽히게 씁니다. 차원 3의 부피 물리 그룹은 `field.region_names`
  순서로 1부터 n까지 번호를 매기고 바디 ID로 이름을 붙입니다. 차원 2의 면 물리 그룹은 `field.boundary_faces`
  순서로 1부터 m까지 번호를 매기고 면 참조로 이름을 붙입니다. 사면체와 경계 삼각형만 씁니다. 접촉은 그룹으로
  쓰지 않고, 떨어진 쌍은 한 점의 두 절점을 그대로 둡니다. `meshine.write_msh`가 거부하는 이름(UTF-8로 128바이트
  초과, 또는 큰따옴표·NUL·줄바꿈 포함)은 `reason` `name`과 `params.name`의 `CAD_EXPORT`로 거부합니다.
  `gmshio.read_msh`로 다시 읽으면 같은 절점, 사면체, 영역, 경계 면이 나옵니다.
- **결과(`vtu`).** `simcase.export_cad_record(record, output, *, time_index=-1)`이며, 선택 extra
  `simcase[export]`(meshio)로 `simcase.export`가 VTU를 쓰는 대로(이진, zlib) 쓰고, 물리량 등록부에서 가져온
  FieldData 블록 `units`와 `conventions`를 둡니다. 배열은 기록의 64비트 값을 바꾸지 않고 씁니다.

  | 기록 필드 | VTU 배열 | 종류 | 단위 |
  |---|---|---|---|
  | `temperature_k` | `temperature` | 점 | K |
  | `potential_v` | `electric_potential` | 점(절연 바디만의 절점에서 NaN) | V |
  | `displacement_m` | `displacement` | 점, 성분 3 | m |
  | `current_density_a_m2` | `current_density` | 셀, 성분 3 | A/m² |
  | `von_mises_pa` | `von_mises_stress` | 셀 | Pa |
  | `principal_stress_pa` | `principal_stress` | 셀, 내림차순 성분 3 | Pa |
  | `regions` | `tetrahedron_regions` | 셀, 정수, `field.region_names`의 번호 | 없음 |

  `principal_stress`는 아직 등록부에 없습니다. 갈래 C가 따로 커밋해 physmat에 더합니다(Pa, 내림차순 주값 셋의
  벡터). 과도 기록은 `export_time_series`로 저장 시각마다 VTU 하나와, timestep이 저장 시각(초)인 ParaView
  모음(`.pvd`)을 쓰며, 서버는 이를 ZIP 하나로 답합니다. meshio가 없으면 `reason` `meshio`의 `CAD_EXPORT`로
  거부합니다.
- **재현 꾸러미(`bundle`).** `manifest.json`, `document.json`, `record.json`의 ZIP입니다. manifest는 `{"format": "openphysics-cad-run", "version": 1, "result", "study", "settings", "mesh_key", "versions", "document_sha256"}`를 담고, `versions`는 기록의 것과 작업기 빌드입니다. 같은 환경에서 그 설정으로 문서를
  돌리면 `run`과 `measured` 말고는 기록이 다시 나옵니다.

읽기는 `cad-sweep-v1` 기록의 모든 단계에서 이 절이 적지 않은 필드를 거부합니다.

## 11. 거부 코드

버전 11의 코드가 적용됩니다. 새 코드와 바뀐 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_COMPARE` | 요청대로 비교할 수 없는 두 기록. `params.reason`은 `kind`, `mesh`, `maps` |
| `CAD_EXPORT` | 쓸 수 없는 내보내기. `params.reason`은 `meshio`(선택 extra `simcase[export]`가 설치되지 않음), `maps`(maps 없는 기록), `name`(`params.name`과 함께, MSH 작성기가 거부하는 이름) |
| `CAD_MESH_LIMIT` | 보정 추정에서 오는 `reason` `memory`에도 씀(8절) |
| `CAD_RESULT_LIMIT` | 메시에서 오는 `reason` `memory`에도 씀(8절) |
| `CAD_FEATURE_IN_USE` | 훑기가 가리키는 것에도 씀(7절), 치수 구속이면 `dimension` |

## 12. 호환성과 배포

- **읽기.** 읽기는 버전 1–12를 받습니다. 버전 11 파일은 먼저 버전 11 문법으로 검사하고, 그다음 버전만 12가
  됩니다.
- **저장**은 버전 12를 씁니다. 버전 10과 11 기록은 뜻을 유지하고, 그 읽기는 버전 10부터 12까지의 문서
  (`cad-structural-v1`은 11부터 12)와 선택 항목 `measured`를 받습니다.
- **이전 Studio 빌드**는 버전 11까지 읽고 버전 12를 `CAD_VERSION_NEWER`로 거부합니다.
- **작업기.** 프로토콜 8과 PLC는 바뀌지 않습니다. 점은 보통 문서입니다.
- **배포.** 작업기 바이너리는 번들된 Rust crate마다 이름, 버전, 라이선스를 적은 고지 파일과 함께 배포하며,
  고지 파일은 빌드의 lock 파일에서 만듭니다. 설치된 휠과 바이너리는 지금 `tools/check_licenses.py`가 휠을
  검사하듯 검토된 목록과 대조합니다.

## 13. 갈래별 몫

| 갈래 | 맡는 곳 | 내놓는 것 |
|---|---|---|
| A — 스키마와 편집 | 버전 11과 같음 | Studio와 작업기의 버전 12 읽기, 검사, 저장; 올리기; 3, 5, 7절; `cadSweepPoint`; 10절의 기록 읽기(훑기, `measured`); `cadRecordSummary`, `compareCadRecords`, `cadSummaryCsv`, `cadSweepCsv`, `cadTimeSeriesCsv`; 훑기의 `cadRecordView` |
| B — 작업기 | `document.rs` 밖의 `tools/studio_cad/` | 새 작업기 경로는 없을 것으로 봄(점은 보통 문서); 12절의 작업기 고지 파일과 설치본 점검; C와 함께 `cad_support.md` |
| C — 풀이 | `cad_study.py`, `cad_runs.py`, 내보내기 모듈 | 훑기 작업(순서대로 점, 진행, 점별 실패, 시간 한도, 취소, 메시 재사용); `cadSweepPoint`와 같은 Python의 점 문서; 보정 추정, 메모리 모형, 추정 경로; 메시 뒤 메모리 검사; `measured`; A의 것과 바이트까지 같은 Python 요약과 CSV; MSH, VTU, 꾸러미 내보내기와 내보내기 경로; physmat의 `principal_stress`(따로 커밋); B와 함께 `cad_support.md` |
| D — Studio | 버전 11과 같음 | 훑기 편집기(매개변수 고르기, 입력한 순서의 값, 고른 간격과 로그 간격 도우미); 실행 전 추정; 훑기 진행("점 k / n"과 단계)과 점별 거부; 결과 표와, 값에 대한 아무 요약 이름의 그래프; 한 점을 실행으로 돌리기; 비교 화면(한 메시면 장 차, 아니면 요약 표); 내보내기 메뉴(내려받기); 새 거부의 영어와 한국어 |
| E — 인수 | 6c단계 모음 | 구현 전에 등록하는 사례: 길이를 훑은 막대의 저항(정확, `R = L/(σA)`), 두께를 훑은 판의 열류(`∝ 1/t`), 길이와 Young 률을 훑은 막대의 늘음(`δ = FL/(EA)`), 점 하나가 거부되는 훑기, 독립적으로 되읽어 기록과 비트까지 비교하는 VTU, 같은 메시로 되읽히는 MSH, 모델을 자기 자신과 비교(모든 차 0), 한도 거부, `run`과 `measured` 말고는 같은 기록을 주는 재실행 |

## 14. 검토 질문과 답

첫 검토(갈래 C, D, E)의 요청으로, 이 초안에 넣은 것:

- **매개변수(D, E).** 매개변수는 JSON pointer가 아니라 ID로 수치 필드 하나를 가리킵니다. 그래야 명령 순서를
  바꾸는 편집 뒤에도 남습니다. 치수 구속은 ID와 함께 스케치도 필요합니다(구속 ID는 스케치 안에서만 유일).
  그래서 `{kind, sketch, constraint}`입니다. `young_modulus`를 비롯한 재료 값도 훑을 수 있습니다(E).
- **값(D).** 입력한 순서로 두고 그 순서로 돌립니다. 서로 다르고 2개에서 16개이며, 정렬하지 않습니다.
- **요약(D, E).** 결과 종류마다 고정된 이름 목록이며, 모델 전체 값(`maximum_k`, `resistance_ohm`,
  `max_displacement_mm`, `max_von_mises_pa`)이 먼저 오고 반력 크기가 들어갑니다. Studio는 이 이름만
  그래프에 씁니다.
- **내보내기(C, D, E).** Studio는 문서와 표를 기록에서 씁니다. 서버는 Studio가 보낸 기록에서 MSH, VTU, CSV,
  꾸러미를 씁니다(실행의 기록이 저장된 세션에서 올 수 있어서 경로는 실행 ID가 아니라 기록을 받음). 표의 수
  형식, VTU 배열의 이름·종류·단위, MSH 그룹 번호와 이름, 재현 검사가 빼는 필드는 10절에 정했습니다.
- **MSH(C, 조정).** `meshine.write_msh`를 그대로, 기록의 장에서 씁니다. 접촉은 쓰지 않고, 그 작성기가 거부하는
  이름은 `reason` `name`의 `CAD_EXPORT`입니다. 모든 CAD 면 참조가 그 이름 검사를 통과하는지(`/`는 허용)는
  C가 먼저 시험합니다.
- **주응력(C).** `stress`의 단위를 빌린 스칼라 배열 셋 대신 physmat에 새 등록부 물리량 `principal_stress`를
  둡니다.
- **한도(C).** 메시 전 추정은 모음에서 보정하고 그것으로만 거부합니다. 정확한 메모리 검사는 메시 뒤에
  합니다(`reason` `memory`의 `CAD_RESULT_LIMIT`).
- **비교(C, D).** 장 차는 같은 메시 키와 같은 절점·사면체 수가 필요합니다. 아니면 Studio는 요약 차를
  보입니다.

열린 질문:

- **Q1 (C, D) 훑기 자체의 시간 한도.** 점마다 900 s이고 취소는 훑기 전체를 버립니다. 훑기 전체에도 한도가
  있어야 하는지(C는 3600 s를 제안), 그리고 취소가 아무것도 저장하지 않는 대신 끝난 점을 남겨야
  하는지(나머지를 `cancelled`로 적은 기록)?
- **Q2 (C) 메모리 모형과 한도.** 스터디 종류별 풀이 최대 메모리의 모형과, 실행 하나의 기본 한도는? C가
  모음에서 둘 다 맞추고 15절에 적습니다.
- **Q3 (D, E) 뺀 매개변수 종류.** 바디 설정(`heat_source_density`, `mesh_size`)과 스터디
  필드(`reference_kelvin`, 과도 스터디의 끝 시각)는 이 초안에서 훑을 수 없습니다. 넣어야 할 것이 있는지?
- **Q4 (B) 작업기.** 점마다 문서를 재생하면 충분한지, 치수만 바뀔 때 작업기에 더 빠른 경로가 필요한지?
- **Q5 (E) 요약 이름.** 등록할 사례에 충분한지?
- **Q6 (모두) 넘겨받은 열린 항목.** 버전 11 14절의 반올림 바닥, 메시 키의 프로세서 의존, 6a단계 질문은
  열린 채로 두고 여기서 정하지 않습니다.

## 15. 구현 노트

갈래들이 착지하면서 A, B, C, D 순서로 더합니다.
