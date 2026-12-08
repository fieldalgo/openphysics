# CAD 문서 버전 5: 면 위 작업면, 원과 원호, 피처, 면 출처

[English](../../../../../packages/simcase/cad_document_v5.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 4](cad_document_v4.md)

**상태: 계약, 일부 구현됨.** 이 문서는 Studio CAD 3단계인 기본 파라메트릭 모델링의
계약입니다. Studio와 CAD 작업기는 버전 5를 읽고 검사하고 저장하며 버전 1–4를 올립니다(1–6절, 11절,
12절). 작업기는 아직 버전 4 형상 범위만 만들고 다른 버전 5 구성은 거부합니다(14절). 13절의 갈래가
나머지를 구현합니다.
나중에 계약을 고칠 수 있습니다. 고치는 변경은 이 문서와 영어 문서, 영향을 받는 시험을 함께 고칩니다.

버전 5는 [버전 4](cad_document_v4.md)를 넓힙니다. 버전 4의 식별자, 단위, 면 참조 문법, 조건, 이전
규칙, 실행 취소 규칙을 그대로 둡니다. 이 문서가 다시 적지 않은 규칙은 여기서 가리키는 버전 4의 절을
그대로 따릅니다. 버전 5가 더하는 것:

- 임의 평면, 모델의 평평한 면, 또는 그 둘에서 띄운 평면 위의 스케치;
- 원, 원호, 보조 곡선과 더 많은 스케치 구속, 그리고 어떤 개체가 자유롭고 어떤 구속이 충돌하는지
  알려 주는 진단;
- 순서 있는 피처 목록 하나에 여러 스케치와 피처: 돌출, 회전, 구멍, 불리언, 그리고 새로 만들기·
  합치기·빼기·교집합 연산;
- 새 피처가 만드는 면의 출처와 참조, 그리고 그 면이 뒤의 피처를 거치며 따라가는 방법;
- 피처 트리 편집: 피처의 매개변수나 스케치 바꾸기, 옮기기, 지우기, 돌출의 평평한 면 끌기.

메시 생성과 열 해석은 이 버전에서 버전 4의 형상 범위만 받습니다(10절). 곡면, 구멍 난 면, 여러
바디는 만들고 저장하고 측정하지만 메시를 만들지 않습니다. 그것은 4단계 몫입니다.

## 1. 문서

```json
{
  "format": "openphysics-cad",
  "version": 5,
  "name": "Bracket",
  "unit": "mm",
  "next_id": 10,
  "workplanes": [{"id": "wp4", "on_face": "body3/extrude2/sketch1/end", "offset": 0}],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "XY",
     "points": [{"id": "a", "xy": [0, 0]}, {"id": "b", "xy": [40, 0]},
                {"id": "c", "xy": [40, 20]}, {"id": "d", "xy": [0, 20]}],
     "lines": [{"id": "bottom", "start": "a", "end": "b"}, {"id": "right", "start": "b", "end": "c"},
               {"id": "top", "start": "c", "end": "d"}, {"id": "left", "start": "d", "end": "a"}],
     "arcs": [], "circles": [],
     "constraints": [{"id": "origin", "kind": "origin", "point": "a"},
                     {"id": "align-bottom", "kind": "horizontal", "line": "bottom"},
                     {"id": "align-right", "kind": "vertical", "line": "right"},
                     {"id": "align-top", "kind": "horizontal", "line": "top"},
                     {"id": "align-left", "kind": "vertical", "line": "left"},
                     {"id": "width", "kind": "length", "line": "bottom", "value": 40},
                     {"id": "height", "kind": "length", "line": "right", "value": 20}]},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 6, "flip": false},
    {"op": "sketch", "id": "sketch5", "plane": "wp4",
     "points": [{"id": "p6", "xy": [20, 10]}], "lines": [], "arcs": [], "circles": [],
     "constraints": [{"id": "k7", "kind": "coordinate", "point": "p6", "axis": "x", "value": 20},
                     {"id": "k8", "kind": "coordinate", "point": "p6", "axis": "y", "value": 10}]},
    {"op": "hole", "id": "hole9", "sketch": "sketch5", "body": "body3", "diameter": 8,
     "depth": "through"}
  ],
  "conditions": []
}
```

작업면 `wp4`는 판의 윗면 덮개 위에 있고, 그 틀은 `sketch1`의 틀을 깊이만큼 올린 것입니다(4절). 구멍
중심은 그 틀의 원점에서 치수를 잽니다.

읽는 쪽은 모든 단계에서 모르는 키를 거부하고, 지원하는 것보다 새 `version`을 거부합니다
(`CAD_VERSION_NEWER`). 버전 4의 1절과 같습니다. 이 문서가 선택 키로 표시하지 않은 키는 모두
필수입니다. 빈 목록은 `[]`로 씁니다. 선택 키는 기본값과 다를 때만 써서 저장 결과가 바이트 단위로
안정되게 합니다.

## 2. 식별자

버전 4의 2절을 따릅니다. 새 개체는 접두어 `arc`, `circle`, `revolve`, `hole`, `boolean`을 씁니다.
`#`는 계속 예약해 둡니다(7절).

## 3. 단위

버전 4의 3절을 따릅니다. 더해서:

- 문서 단위를 쓰는 길이: 스케치 좌표와 원의 반지름, `length`·`coordinate`·`distance`·`radius`·
  `diameter` 구속의 값, 돌출과 구멍의 깊이, 구멍 지름, 작업면의 원점과 띄운 거리. 단위를 바꾸면
  이 값들을 모두 정확한 비율로 곱합니다.
- 각도는 도 단위입니다: `angle` 구속과 회전 각도. 단위를 바꿔도 그대로입니다.
- 버전 4의 값 범위는 밀리미터로 바꾼 뒤에 적용합니다. 길이는 10⁻⁵–10⁶ mm, 좌표·`coordinate` 값·
  작업면 띄운 거리는 |값| ≤ 10⁶ mm이며 0이나 음수일 수 있습니다. 각도는 회전에서 (0, 360],
  `angle` 구속에서 (0, 180)입니다.

## 4. 작업면

스케치의 `plane`은 내장 평면(`XY`, `YZ`, `ZX`, 버전 4의 4절과 같음) 또는 작업면 ID를 가리킵니다.
작업기는 이 모든 평면에 스케치를 만듭니다. 버전 5 작업기는 `CAD_PLANE_UNSUPPORTED`를 더 내지
않습니다. 작업면은 다음 중 하나입니다.

- **명시한 평면:** `{"id", "origin", "x_axis", "normal"}`, 버전 4와 같습니다.
- **면 위 평면:** `{"id", "on_face": <면 참조>, "offset": <길이>}`. 평면은 이름 붙은 평평한 면 위에
  놓이고, 면의 바깥 법선 방향으로 `offset`만큼 옮겨집니다(음수면 재료 안쪽으로). 틀은 그 면을 만든
  피처에서 오며, 잘린 면의 모양이나 커널 번호에서 오지 않습니다. 그래서 면 위 스케치는 치수가 바뀔
  때 면과 함께 움직입니다.

  | 면 | 원점 | `x_axis` | 법선 |
  |---|---|---|---|
  | 돌출 `end` | 스케치 평면 원점을 부호 있는 깊이만큼 옮긴 점 | 스케치 평면의 것 | 돌출 방향 |
  | 돌출 `start` | 스케치 평면 원점 | 스케치 평면의 것 | 돌출 방향의 반대 |
  | 스케치 선의 돌출 옆면, 또는 그 분할 자식 | 스케치 평면 위에서 풀린 선의 시작점 | 선의 방향(시작→끝) | 바깥쪽 |
  | 회전 `start`(각도 < 360) | 스케치 평면 원점 | 스케치 평면의 것 | 바깥쪽 |
  | 회전 `end`(각도 < 360) | 스케치 평면 원점을 축 둘레로 각도만큼 돌린 점 | 스케치 평면의 것을 돌린 것 | 바깥쪽 |
  | 구멍 `floor` | 바닥의 구멍 중심 | 구멍 스케치 평면의 것 | 바깥쪽(입구 쪽) |

  모든 평면처럼 `y_axis = normal × x_axis`입니다. 다른 종류의 면이나 평평하지 않은 면은
  `CAD_PLANE_FACE`로 거부합니다. 면은 그 작업면을 쓰는 스케치보다 앞선 명령들로 만든 모델에서
  찾습니다. 거기서 참조가 풀리지 않으면 스케치를 `/workplanes/<i>/on_face`에서 `CAD_REF_UNRESOLVED`로
  거부합니다.

면 위 평면에서 그 면을 없애는 편집은 거부하고 마지막 유효 모델을 유지합니다(9절). 사용자는 먼저
스케치를 다른 평면으로 옮깁니다.

## 5. 스케치

스케치는 `{"op": "sketch", "id", "plane", "points", "lines", "arcs", "circles", "constraints"}`입니다.
스케치 좌표 `[x, y]`는 평면의 틀 기준입니다. 점과 원의 위치는 풀이의 시작값이고, 모양은 구속이
정합니다.

- **선:** `{"id", "start", "end"}`.
- **원호:** `{"id", "center", "start", "end"}`. 스케치 틀에서 `center`를 중심으로 `start`에서 `end`까지
  반시계 방향입니다. 반지름은 `|start − center|`이고, 풀이가 `|end − center|`를 같게 유지합니다.
- **원:** `{"id", "center", "r"}`. `r`은 시작 반지름입니다.
- 어느 곡선이든 `"construction": true`(선택, 기본값 false)를 가질 수 있습니다. 보조 곡선은 구속에는
  참여하지만 윤곽에는 들어가지 않습니다.

**윤곽.** 보조가 아닌 곡선은 닫힌 고리를 이뤄야 합니다. 모든 끝점을 곡선 끝 정확히 두 개가 공유하고,
원은 그 자체로 고리입니다(아니면 `CAD_SKETCH_OPEN`). 두 곡선 끝이 같은 점을 가리키거나, 유지된
`coincident` 구속으로 이어진 점들을 가리키면 끝점을 공유한 것입니다(점에 붙이는 스냅이 이 구속을
씀, 아래 참조). 그렇게 이어진 점 묶음은 고리의 꼭짓점 하나입니다. 고리끼리 엇갈리거나 닿으면 안 됩니다. 다른 고리
안의 고리는 그 고리의 구멍이고, 구멍 안의 고리는 새 영역입니다. 이렇게 찾은 영역들이 스케치의
윤곽입니다. 피처는 스케치의 모든 영역을 씁니다. 곡선이 없는 스케치는 점만 가지며 구멍에만 쓸 수
있습니다.

**구속.** 각 구속은 `id`와 `kind`를 가지며 자기 스케치의 개체만 가리킵니다.

| 종류 | 필드 | 뜻 |
|---|---|---|
| `fixed` | `point` | 점이 저장된 위치에 머묾 |
| `origin` | `point` | 점이 평면 원점에 있음 |
| `coincident` | `points: [p, q]` | 두 점이 겹침 |
| `point_on` | `point`, `curve` | 점이 선, 원호, 원 위에 있음 |
| `midpoint` | `point`, `line` | 점이 선의 중점 |
| `horizontal`, `vertical` | `line` | 스케치 x축 또는 y축에 평행 |
| `parallel`, `perpendicular` | `lines: [l, m]` | 두 선 |
| `equal` | `curves: [c, d]` | 같은 길이(두 선) 또는 같은 반지름(두 원호나 원) |
| `tangent` | `curves: [c, d]` | 선과 원호·원, 또는 두 원호·원이 만나거나 닿는 곳에서 접함 |
| `concentric` | `curves: [c, d]` | 두 원호나 원이 중심을 공유 |
| `length` | `line`, `value` | 선 길이 |
| `coordinate` | `point`, `axis`(`x` 또는 `y`), `value` | 평면 틀에서 점의 부호 있는 좌표; 0이나 음수일 수 있음 |
| `distance` | `from`, `to`, `value` | 점과 점, 또는 점과 선(수직 거리) |
| `radius`, `diameter` | `curve`, `value` | 원호나 원의 반지름·지름 |
| `angle` | `lines: [l, m]`, `value` | `l`에서 `m`까지 반시계 방향 각도(도) |

`length`, `coordinate`, `distance`, `radius`, `diameter`, `angle`은 **치수**입니다. Studio는 그
`value`를 제자리에서 고칩니다(버전 4의 7절).

**진단.** 스케치를 푸는 모든 재생은 스케치마다 `degrees_of_freedom`, `free`(구속이 완전히 정하지 못한
점과 곡선의 ID), `conflicting`, `redundant`를 알립니다. 두 목록은 문서 순서로 정합니다. 구속이 그
앞에서 유지된 구속들과 함께 만족될 수 없으면 `conflicting`, 그 구속들이 이미 정하고 있으면
`redundant`입니다. 두 종류 모두 유지하지 않으며, `degrees_of_freedom`과 `free`는 유지된 구속만으로
셉니다. 치수를 다 단 직사각형 뒤에 윗변 길이를 하나 더 주면 마지막 구속만 충돌입니다. 피처는 자유도가 0이고 충돌·중복 구속이 없는 스케치만 쓸 수
있습니다. 아니면 그 피처를 `CAD_SKETCH_CONSTRAINTS`로 거부하고, 거부의 `params`에 `sketch`,
`degrees_of_freedom`, `free`, `conflicting`, `redundant`를 담습니다. 아직 어떤 피처도 쓰지 않는
스케치는 구속이 부족해도 됩니다. 저장된 위치에서 출발해 풀고 진단을 알려, 사용자가 무엇이 아직
자유로운지 볼 수 있게 합니다. Studio는 이 필드로 영어와 한국어 설명을 씁니다.

**스냅**은 Studio의 그리기 도움입니다. 스냅은 같은 편집 작업 안에서 명시적인 구속을 씁니다. 점에
붙이면 `coincident`, 곡선에 붙이면 `point_on`, 수평·수직에 붙이면 `horizontal`·`vertical`, 중점에
붙이면 `midpoint`입니다. 격자 스냅은 저장 좌표만 정합니다. 암묵적으로 저장하는 것은 없습니다.

## 6. 피처

`commands`는 순서 있는 피처 목록입니다. 명령은 앞선 명령이 정의한 개체만 가리킬 수 있습니다
(아니면 그 경로에서 `CAD_FEATURE_ORDER`). 스케치 하나는 피처 하나만 쓸 수 있습니다
(`CAD_SKETCH_REUSED`). 모든 피처는 `body`에 자기가 만드는 바디(연산 `new`) 또는 바꾸는 기존 바디를
적습니다.

앞의 `boolean`이 소비한 바디는 더는 없습니다. 뒤의 명령이 그 바디를 `body`나 `tools`에 적으면 그
명령의 경로에서 `CAD_FEATURE_ORDER`로 거부하고, `params`는
`{"body": <그 바디>, "consumed_by": <그 불리언의 ID>}`입니다. 명령을 그 불리언 앞으로 옮기면
풀립니다. `boolean`의 `tools`에는 바디가 하나 이상 있어야 하며, 자기 `body`를 넣거나 같은 바디를 두
번 넣을 수 없습니다(아니면 `/commands/<i>/tools`에서 `CAD_SCHEMA`). 두 검사 모두 문서만 보고 하므로
Studio와 작업기가 형상을 만들기 전에 똑같이 거부합니다.

| 명령 | 필드 | 설명 |
|---|---|---|
| `extrude` | `sketch`, `body`, `operation`, `depth`, `flip` | 스케치 법선 방향(`flip`이면 반대)으로 `depth`만큼. `start`는 스케치 평면의 덮개, `end`는 깊이 끝의 덮개입니다. |
| `revolve` | `sketch`, `body`, `operation`, `axis`, `angle`, `flip` | `axis`는 시작→끝 방향을 가진 스케치의 보조 선, 또는 평면 원점을 지나는 스케치 축 `"x"`·`"y"`입니다. 축 방향 기준 반시계(오른손; `flip`이면 시계) 방향으로 `angle`도 돌립니다. 윤곽은 축의 한쪽에 있어야 하며 축에 닿을 수는 있습니다(아니면 `CAD_REVOLVE`). 360도면 덮개가 없습니다. |
| `hole` | `sketch`, `body`, `diameter`, `depth` | 점만 있는 스케치의 점마다 원통 구멍 하나를, 스케치 평면에서 법선 반대 방향으로 냅니다. `depth`는 스케치 평면에서 잰 길이(평평한 바닥) 또는 `"through"`(바디 전체를 관통)입니다. 평면은 바디 밖에 있어도 되며, 도구가 바디에 닿지 않을 때만 `apart`입니다. |
| `boolean` | `body`, `operation`, `tools` | `body`와 목록의 바디들의 `union`, `cut`, `intersect`. 목록의 바디는 소비됩니다. |
| `split_side` | `line`, `children` | 버전 4와 같고, 어느 돌출의 옆면에나 씁니다. |

`extrude`와 `revolve`의 `operation`은 `new`, `join`, `cut`, `intersect`입니다. `join`, `cut`,
`intersect`는 피처의 솔리드를 `body`와 합칩니다. `hole`은 빼기입니다.

**바디.** 재생 뒤의 모델은 만들어지고 소비되지 않은 바디들의 집합입니다. 각 바디는 연결된 솔리드
하나여야 합니다. 비어 있거나 여러 조각으로 갈라지는 결과는 `CAD_BOOLEAN`(또는 `CAD_HOLE`)으로
거부하고, 도구가 바디에 닿지 않는 빼기·구멍·교집합도 거부합니다. `params.reason`은 `empty`,
`disconnected`, `apart`, `kernel` 중 하나입니다. 도구는 부피가 겹칠 때만 바디에 닿은 것입니다.
도구가 면이나 모서리로만 바디에 닿는 빼기·구멍·교집합은 `apart`입니다. 면을 공유하는 두 바디의 합치기는
하나로 합쳐지고, 모서리만 공유하는 바디는 두 조각으로 남아 `disconnected`입니다.

## 7. 면 출처와 참조

**참조.** 버전 4의 5절 문법을 피처 종류별로 넓힙니다.

| 피처 | 참조 |
|---|---|
| 돌출 | `<body>/<extrude>/<sketch>/start`, `…/end`, `…/side/<선, 원호, 원>`, `…/side/<분할 자식>` |
| 회전 | `<body>/<revolve>/<sketch>/start`, `…/end`, `…/side/<선, 원호, 원>` |
| 구멍 | `<body>/<hole>/<sketch>/wall/<점>`, `…/floor/<점>` |

`<body>`는 지금 그 면을 가진 바디입니다. 스케치 곡선 하나는 면 하나를 쓸어 냅니다. 원을 돌출하면
반쪽 둘이 아니라 원통 옆면 하나가 됩니다. 축 위의 회전 곡선은 면을 만들지 않습니다. 불리언은 자기
면을 만들지 않습니다. 버전 1–4의 참조는 같은 뜻의 버전 5 참조입니다.

**출처(작업기 프로토콜 4).** 프로토콜 3의 출처(버전 4의 5절)에 다음을 더합니다.

| 출처 | 면 |
|---|---|
| `<sketch>/arc/<arc>`, `<sketch>/circle/<circle>` | 원호나 원이 쓸어 낸 옆면 |
| `<feature>/cap/start`, `<feature>/cap/end` | 돌출, 또는 360도 미만 회전의 덮개 |
| `<hole>/wall/<point>`, `<hole>/floor/<point>` | 구멍 하나의 벽과 바닥 |

면은 커널의 정확한 면 이력으로 뒤의 피처를 거치며 출처를 유지합니다. 그대로 남거나 다르게 잘린
면(`Modified`)은 출처를 유지하고, 여러 면이 합쳐진 면은 그 출처를 모두 나열하며(`join`과 `union`은 모서리를 따라 만나는 같은 평면의
면들을 한 면으로 합칩니다. `cut`과 `intersect`는 합치지 않습니다. 높이가 같은 두 상자의 교집합
덮개처럼 두 피연산자의 겹치는 면 위에 놓인 면은 커널이 알리는 대로 한 피연산자(`body`에 적힌 쪽)의
면에서 `Modified`된 것이며, 그 출처 하나를 나열하고 참조를 가집니다), 연산이 새로 만든
면은 출처가 없습니다. 여러 조각으로 나뉜 면은 각 조각이 같은 출처를 가집니다. 커널이 어떤 단계에서
정확한 이력을 알리지 않으면 작업기는 그 피처를 `CAD_WORKER`, `params.reason` `history`로
거부합니다. 위치나 표본 추출로 짐작하지 않습니다. 이것이 등록된 인수 사례를 막으면 대안은 구현이
아니라 이 문서의 개정으로 정합니다.

그다음 버전 4의 5절 참조 규칙을 그대로 적용합니다. 면은 출처가 정확히 하나이고 다른 면이 그 출처를
갖지 않을 때만 참조를 가집니다. **따라서 이 버전에서는 뒤의 피처가 나눈 면의 조각은 모호하고**,
합쳐진 면도 모호합니다. 이 면들은 `unresolved_sources`에 나열되며, 조건을 받을 수 없고 작업면을
올릴 수도 없습니다. 나뉜 면의 조각에 이름을 붙이는 일은 다음 버전으로 미루며, `#`는 그 용도로
예약해 둡니다.

**응답.** 모델에 대한 프로토콜 4 응답은 `bodies`를 나열하며, 각각 `{"id", "measure", "face_table"}`
입니다. `face_table` 항목은 프로토콜 3 항목에 `surface`(`plane`, `cylinder`, `cone`, `sphere`,
`torus`, `other`)를 더한 것입니다. `sketches`는 스케치 ID를 키로 하는 객체이고, 각 값은 그 스케치의
진단(5절) `degrees_of_freedom`, `free`, `conflicting`, `redundant`입니다. 풀린 스케치 점은 버전 4의
`points_mm` 형태를 유지합니다. 점 ID를 키로 하는 객체 하나이며(ID는 문서 안에서 유일), 각 점은 자기
스케치의 평면 틀 기준입니다.

바디마다 그 바디만의 버전 4 표시 메시 `mesh`(`vertices_mm`, `triangles`, `owners`, `edges_mm`,
`edge_faces`)도 담습니다. `owners`는 그 바디의 면 번호이므로, 바디 `k`에서 고른 삼각형 `t`는
`bodies[k].face_table`에서 `index`가 `owners[t]`인 항목입니다. 프로토콜 3의 최상위 `body`, `measure`,
`face_table`, `mesh`는 프로토콜 4에서 보내지 않습니다. `bodies`가 유일한 자리이며, 바디가 하나인
모델은 `bodies[0]` 아래의 버전 4 대응 그대로입니다. 작업기를 프로토콜 4로 바꾸는 변경은 어느 갈래의
파일이든 그 최상위 필드를 읽는 곳을 같은 착지에서 모두 옮겨, main에서 작업기와 Studio가 어긋나지
않게 합니다.

**변경 기록.** `changeRecord(before, after, {tables})`는 9절의 피처 트리 편집을 포함한 모든 편집에
대해, 두 재생의 프로토콜 4 면 표로 버전 4의 6절 변경 기록을 만듭니다. 면이 달라진 출처마다 옛 면에서
새 면으로 가는 항목 하나를 만들고, 모든 항목이 완전한 집합을 나열하도록 합칩니다. 다른 바디로
옮겨진 면의 출처는 참조의 `<body>` 부분만 바꿉니다. 이것은 부모 하나, 자식 하나인 항목이라 조건이
따라갑니다(규칙 3). 모호한 조각으로 나뉜 면은 풀린 후속 면이 없으므로, 옛 면의 조건은 이유 `split`,
후보 없이 `unresolved`가 됩니다(규칙 5). 합쳐진 면도 참조가 없으므로, 그 부모 면의 조건은 부모를 모두
가진 조건이라도 이유 `merge`, 후보 없이 `unresolved`가 됩니다(후속 면의 참조가 필요한 규칙 3 대신
규칙 4를 적용). 어느 경우에도 조건을 조각이나 합쳐진 면에 조용히
붙이지 않습니다.

피처의 `operation`을 바꾸는 편집은 그 피처가 쓸어 낸 면의 출처를 유지하지만, 사용자에게 돌기 옆면과
홈 벽은 다른 면입니다. 그래서 이런 편집은 출처가 그 피처나 그 스케치를 가리키는 모든 면을 변경
기록에서 후속 면이 없는 것으로 다루고, 그 면의 조건은 이유 `deleted`, 후보 없이 `unresolved`가
됩니다(규칙 2). 사용자가 다시 고릅니다.

## 8. 조건

버전 4의 6절을 이전 규칙까지 그대로 따릅니다. 조건은 어떤 곡면 종류의 면이든 가리킬 수 있습니다.
메시 생성과 풀이는 10절의 제한을 받습니다.

## 9. 편집 작업, 피처 트리, 실행 취소

버전 4의 7절을 따릅니다. 사용자 동작 하나가 이력 항목 하나이고, 성공한 재생만 기록하며, 실행 취소와
다시 실행은 바이트 단위로 같은 JSON을 되살립니다. 피처 트리는 `commands`를 순서대로 보여 주는
화면이며, 각 스케치는 그것을 쓰는 피처 아래에 보입니다. 편집 작업은 다음과 같습니다.

| 작업 | 효과 | 거부 코드 |
|---|---|---|
| 스케치나 피처 추가 | `commands` 끝에 덧붙임, ID는 `next_id`에서 | 재생의 코드 |
| 피처 편집 | 매개변수(`depth`, `angle`, `flip`, `operation`, `diameter`, `axis`, `tools`, `body`) 바꾸기 | 재생의 코드 |
| 스케치 편집 | 곡선, 구속, `plane`을 사용자 동작마다 한 작업으로 바꾸기; 스냅은 그것을 만든 동작의 일부 | 재생의 코드 |
| 치수 편집 | 적용 한 번이 치수 하나 이상의 `value`를 씀 | 재생의 코드 |
| 피처 옮기기 | 명령을 다른 위치로 옮김 | 명령이 자기가 가리키는 명령보다 앞에 오게 되면 `CAD_FEATURE_ORDER` |
| 피처 지우기 | 명령과 그것이 쓰는 스케치를 지움 | 뒤의 명령이나 작업면이 가리키는 동안 `CAD_FEATURE_IN_USE`; `params.dependents`에 나열 |

명령이나 작업면의 필드가 그 피처, 그 스케치나 스케치의 개체, 그 피처가 만드는 바디, 또는 피처 부분이
그 피처인 면 참조를 가리키면 그 명령이나 작업면은 피처를 **가리킵니다**. `params.dependents`는 직접
가리키는 것만 문서 순서로 나열합니다. 사용자는 사슬의 끝부터 지웁니다.
| 면 끌기 | 아래 참고 | 재생의 코드 |

각 작업은 변경 기록(7절)을 계산하고 같은 단계에서 이전 규칙을 적용합니다. 거부된 작업은 문서, 이력,
선택을 바꾸지 않으며 마지막 유효 모델이 화면에 남습니다. 거부는 `path`로 명령이나 작업면을 가리킵니다.

**면 끌기.** 끌기는 저장된 치수 정확히 하나를 고치며, 놓을 때 기록합니다.

- 돌출의 `end` 덮개는 `depth`를 고칩니다. `start` 덮개는 이 버전에서 끌 수 없습니다. 끌면 스케치
  평면이 움직이기 때문입니다.
- 스케치 선의 옆면은 그 선의 위치를 정하는 `length`나 `distance` 치수를 고치며, 스케치에 그런 치수가
  정확히 하나 있을 때만입니다(버전 4의 직사각형 끌기).
- 그 밖의 면은 끌 수 없고, Studio가 대신 고칠 치수를 알려 줍니다.

## 10. 이 버전의 메시 생성과 열 해석

메시 생성(`--plc`)과 열 해석은 버전 4의 형상 범위만 받습니다. 바디가 하나이고 모든 면이 평평하며 각
면의 경계가 고리 하나인 모델입니다. 다른 모델은 메시 생성 전에 `CAD_MESH_UNSUPPORTED`로 거부하며,
`params.reason`은 `bodies`(바디가 둘 이상), `curved`(평평하지 않은 면), `inner_loop`(구멍 난 면) 중
하나입니다. 여럿에 해당하면 이 순서에서 처음 것을 줍니다. 미해결 조건을 먼저 검사하므로
`CAD_UNRESOLVED`(버전 4의 6절)가 `CAD_MESH_UNSUPPORTED`보다 먼저입니다. 4단계가 이 범위를 넓힙니다. 이 거부는 모델의 오류가 아니므로 모델은 계속 편집하고
저장할 수 있습니다.

참조가 없는 면(합쳐진 면이나 나뉜 면의 조각)은 조건이 없는 다른 면처럼 단열면으로 메시를 만들고
풉니다. 내부에서는 바디와 그 바디 `face_table` 안의 위치로 이름을 붙이며, 이 이름은 참조가 아니고
조건을 받을 수 없으며 문서나 저장된 결과에 쓰지 않습니다. 자르기가 도구의 덮개를 없앨 때처럼 면이
남지 않은 출처는 그것만으로 메시 생성을 거부하지 않습니다. 풀리지 않는 조건은 여전히 거부합니다.

## 11. 거부 코드

버전 4의 8절 코드를 따릅니다. 거부는 Studio가 문장을 만들 때 쓰는 값의 객체 `params`를 가질 수
있습니다. 새 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_PLANE_FACE` | 평평하지 않거나 이 문서가 틀을 정하지 않은 면 위의 작업면 |
| `CAD_SKETCH_REUSED` | 두 피처가 쓰는 스케치 |
| `CAD_FEATURE_ORDER` | 명령이 뒤의 개체나 앞의 불리언이 소비한 바디를 가리킴, 또는 옮기면 그렇게 됨 |
| `CAD_FEATURE_IN_USE` | 뒤의 명령이나 작업면이 가리키는 피처는 지울 수 없음 |
| `CAD_REVOLVE` | 윤곽이 축을 가로지름, 축이 잘못됨, 또는 커널이 회전을 거부함 |
| `CAD_HOLE` | 곡선이 있는 구멍 스케치, 바디에 닿지 않는 구멍, 또는 커널 실패 |
| `CAD_BOOLEAN` | 비었거나 갈라졌거나 커널이 거부한 결과, 또는 바디에 닿지 않는 도구 |
| `CAD_MESH_UNSUPPORTED` | 10절의 메시 범위 밖의 모델 |

`CAD_SKETCH_CONSTRAINTS`는 5절의 `params`를 더 가집니다. `CAD_EXTRUDE`는 돌출에 대해 뜻이 그대로입니다.
코드를 더하는 변경은 두 언어의 이 표에 함께 더합니다.

## 12. 호환성

- **읽기.** 읽는 쪽은 버전 1–5를 받습니다. 버전 1–3은 버전 4의 9절대로 버전 4로 올리고, 다시 버전
  4를 버전 5로 올립니다: `version`이 5가 되고, 각 스케치에 `"arcs": []`와 `"circles": []`가, 각 돌출에
  `"operation": "new"`와 `"flip": false`가 붙습니다. 참조, 조건, ID, `next_id`는 그대로입니다.
- **저장**은 버전 5로 씁니다. 올린 파일은 원래 파일과 같은 측정값, 같은 풀린 참조, 같은 조건으로
  재생됩니다.
- **옛 Studio**는 버전 4까지 읽고 버전 5를 `CAD_VERSION_NEWER`로 거부합니다.
- **저장된 CAD 열 해석 결과**는 포함된 문서를 그때의 버전(2–4, 새 실행은 5)으로 유지합니다. 다시
  계산할 때 포함된 문서는 메모리에서만 올립니다.

## 13. 누가 무엇을 바꾸는가

| 갈래 | 맡는 것 | 내는 것 |
|---|---|---|
| A — 스키마와 피처 목록 | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, 새 `workspace-cad-features.mjs`, `tools/studio_cad/document.rs`, `cad_replay.py` 입력 검사, `workspace-cad-heat-record.mjs` | 버전 5 읽기·검사·저장; 버전 1–4에서 올리기; 새 길이의 단위 변경; 9절 작업의 문서 쪽(추가, 편집, 옮기기, 지우기와 `CAD_FEATURE_ORDER`, `CAD_FEATURE_IN_USE`, `CAD_SKETCH_REUSED`) |
| B — 작업기 스케치와 평면 | 새 `tools/studio_cad/sketch.rs`와 `tools/studio_cad/planes.rs`, `replay.rs` 명령 반복의 스케치 부분 | 원, 원호, 보조 곡선과 5절의 구속; 구멍과 여러 영역을 가진 윤곽; 진단; 내장·명시·면 위 평면과 띄운 거리; 모든 평면 위의 돌출; 사례 N3b |
| C — 작업기 피처와 면 출처 | `tools/studio_cad/faces.rs`, 새 `tools/studio_cad/features.rs`, `replay.rs` 명령 반복의 피처 부분과 응답, `cad_mesh.py`, `workspace-cad-changes.mjs` | 돌출 연산, 회전, 구멍, 불리언; 커널 이력을 통한 프로토콜 4 출처와 참조; 9절 편집의 변경 기록; 10절 거부 |
| D — Studio 편집 | `workspace-cad-panel.mjs`, `workspace-cad-plane.mjs`(스케치 화면), `workspace-cad-drag.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, `workspace-model3d-view.mjs`의 CAD 연결, 새 `workspace-cad-sketcher.mjs`와 `workspace-cad-tree.mjs` | 평면이나 평평한 면 고르기; 스냅이 있는 선·원·원호 도구; 영어·한국어 진단과 함께 치수·구속 편집; 피처 트리; 면 끌기; 동작마다 이력 항목 하나 |

`workspace-cad-selection.mjs`, `workspace-cad-boundaries.mjs`, `workspace-cad-topology.mjs`,
`workspace-cad-history.mjs`, `workspace-cad-mesh.mjs`, `workspace-cad-heat.mjs`, `cad_heat.py`는
버전 4의 동작을 유지합니다. 이 중 하나를 바꿔야 하는 갈래는 이 문서를 통해 조정합니다. 조건 이전은
`changeRecord → applyChangeRecord` 한 경로를 유지합니다.

`replay.rs`는 분배기가 됩니다. 입력 형식은 갈래 A, 스케치 단계는 B, 피처 단계와 응답은 C가 맡습니다.
나중에 착지하는 갈래가 rebase합니다. 인수 사례와 독립 기대값은 네 갈래와 따로 등록합니다.

## 14. 구현 메모

버전 4의 11절은 이 문서와 어긋나지 않는 범위에서 적용합니다. 버전 5 구현이 위 규칙을 어떻게 읽는지
적는 메모는 구현 갈래가 여기에 더합니다.

- **읽기와 쓰기.** `workspace-cad-schema.mjs`(Studio)와 `tools/studio_cad/document.rs`(작업기)는 같은
  검사와 같은 올리기를 하고, 문서 오류마다 같은 코드와 포인터를 줍니다
  (`tests/simcase/studio_cad_schema.cjs`). 버전 4 파일은 먼저 버전 4 문법으로, 쓰인 그대로의 파일을
  가리키는 포인터로 검사합니다. 버전 5가 더한 키는 `CAD_SCHEMA`, 면 위 작업면은 여전히
  `CAD_PLANE_UNSUPPORTED`, 뒤의 스케치를 가리키는 명령은 `CAD_ID_UNKNOWN`입니다. 그다음 올리고(12절)
  버전 5로 검사합니다. 버전 1–3은 전처럼 버전 4로 올린 뒤 버전 5로 올립니다. 올리기는 1절의 키 순서로
  씁니다.
- **순서와 재사용.** 뒤의 명령이 정의하는 개체(스케치, 스케치의 선, `new` 피처가 만드는 바디, 스케치의
  작업면이 놓인 면 참조의 피처 부분)를 가리키는 필드는 그 명령의 경로 `/commands/<i>`에서
  `CAD_FEATURE_ORDER`입니다. 문서 순서로 처음 그런 명령을 가리킵니다. 어떤 명령도 정의하지 않는 이름은
  필드 경로에서 그대로 `CAD_ID_UNKNOWN`입니다. 한 스케치를 쓰는 두 번째 피처는 그 명령 경로에서
  `CAD_SKETCH_REUSED`입니다. `join`, `cut`, `intersect`, 구멍, 불리언의 바디와 각 불리언 도구는 앞의
  `new` 피처가 만들고 앞의 불리언이 소비하지 않은 것이어야 합니다. 소비된 바디는 6절대로
  `params` `{body, consumed_by}`와 함께 두 읽기 모두에서 거부합니다.
- **스케치 개체.** 종류가 틀린 구속 필드(원호를 가리키는 `line`, 선을 가리키는 `radius`의 `curve`)는 그
  필드에서 `CAD_ID_UNKNOWN`입니다. 구속이 이을 수 없는 쌍(선과 원의 `equal`, 두 선의 `tangent`)은 그
  `curves`에서 `CAD_SCHEMA`입니다. 회전의
  `axis`는 `x`, `y`, 또는 그 스케치의 선이어야 합니다(`CAD_ID_UNKNOWN`). 그 선이 보조선인지는 작업기가
  확인하고(`CAD_REVOLVE`), 곡선이 있는 구멍 스케치도 그렇습니다(`CAD_HOLE`). `construction: false`는
  받아서 쓰인 그대로 둡니다. 쓰는 쪽은 이를 적지 않습니다.
- **면 위 작업면.** 읽는 쪽은 `on_face`가 참조 문자열인지, 그 피처 부분이 작업면을 쓰는 스케치보다 뒤에
  만들어지지 않는지 확인합니다. 면이 있는지와 평평한지는 작업기가 판단합니다(`CAD_REF_UNRESOLVED`,
  `CAD_PLANE_FACE`).
- **작업기 범위.** 작업기는 5절의 모든 곡선과 구속 종류를 가진 스케치를 `XY`, `YZ`, `ZX`와 명시 작업면
  위에서 모두 풀고 그 진단을 알려 줍니다. 돌출은 여전히 모든 스케치 뒤에 직선으로 둘러싼 영역 하나의
  `new` 돌출 하나만 만들고, 버전 4와 같이 응답합니다. 이를 만드는 갈래가 들어올 때까지 원호, 원, 구멍이나
  여러 영역이 있는 윤곽의 돌출은 돌출의 경로에서, `new`가 아닌 연산, 뒤집은 돌출, 두 번째 피처, 회전,
  구멍, 불리언은 그 구성의 경로에서 모두 `CAD_REPLAY`로 거부합니다. 스케치를 놓을 때는 아직 면이 없으므로
  면 위 작업면의 스케치는 작업면의 `on_face`에서 `CAD_REF_UNRESOLVED`입니다. 응답은 프로토콜 4가 대신할
  때까지 `sketches` 옆에 버전 4 필드 `degrees_of_freedom`, `area_mm2`, `lines_mm`, `closed_profiles`
  (마지막 스케치의 값)를 유지합니다.
- **스케치 단계.** `coordinate`는 축 위 그 값에 놓인 고정 보조점과 풀이기의 "같은 x" 또는 "같은 y"
  관계로 지킵니다. 풀이기의 축 거리에는 부호가 없기 때문입니다. 모든 구속이 함께 풀리면 `redundant`는
  풀이기가 순서대로 찾은 목록에 앞선 구속을 그대로 되풀이한 구속을 더한 것입니다. 그렇지 않으면 저장된
  위치에서 시작해 문서 순서로 구속을 하나씩 더하고, 유지한 구속과 함께 풀리지 않는 구속을
  `conflicting`으로 둡니다. `free`는 ID 순입니다. 고리는 같은 곡선에 대한 풀이기의 윤곽 탐색으로
  확인합니다. 탐색이 찾은 고리가 모두 온전한 곡선으로 이루어져야 하므로, 교차하거나 닿는 고리는
  `CAD_SKETCH_PROFILE`입니다. 피처는 `CAD_SKETCH_OPEN`(스케치의 경로), `CAD_SKETCH_CONSTRAINTS`(피처
  자신의 경로), `CAD_SKETCH_PROFILE`(스케치의 경로) 순서로 확인합니다.
- **저장된 열해석 결과.** Studio는 담긴 버전 4나 5 문서를 그 버전의 전체 읽기로 검사합니다.
  `cad_heat.py`는 버전 4와 5 문서의 조건을 똑같이 읽습니다. 지도와 함께 저장된 결과에서 참조가 있는
  표면 면은 그 이름 하나와 `field.boundary_faces`의 경계 삼각형을 갖고, 참조가 없는 면(10절)은
  `names: []`이며 경계 항목이 없으므로 내부 태그를 쓰지 않습니다. 이름은 그 결과 문서의 면 참조
  (`<body>/<feature>/<sketch>/…`, 피처는 그 명령 중 하나)이며 태그가 아닙니다. 모든 경계 항목은 이름
  있는 면의 것이며, 각 면은 삼각형 수를 유지합니다.
- **피처 목록 작업.** `workspace-cad-features.mjs`가 9절의 문서 쪽을 맡습니다. `addCommands`,
  `addSketch`, `addFeature`, `editFeature`, `moveFeature`, `deleteFeature`, `featureDependents`입니다.
  각각 유효한 문서를 유효한 문서로 바꾸고 입력은 그대로 두며, 아니면 읽기의 거부를 던집니다. 재생,
  변경 기록, 이력 항목은 호출하는 쪽이 만듭니다. `addSketch`는 스케치 ID를 `next_id`에서 받고, 이어서
  ID 없이 주어진 점, 곡선, 구속의 ID(`p`, `l`, `arc`, `circle`, `k`)를 받습니다. `on_face`가 있으면
  먼저 작업면(`wp`, 따로 주지 않으면 오프셋 0)을 만듭니다. `addFeature`는 피처 ID, `new` 돌출·회전의
  바디, 옆면 분할의 두 자식 순으로 ID를 받으므로, 빈 문서에서 그린 부품은 말뭉치 고정물의 ID
  (`sketch1`, `extrude2`, `body3`, `wp4`, `sketch5`, `p6`, `hole7`)를 갖습니다. `moveFeature(doc, id, to)`는
  명령을 새 목록의 `to` 위치에 둡니다. `deleteFeature`는 명령과 그것이 쓰는 스케치를 지웁니다. 그
  면 위의 작업면은 사용자가 지울 때까지 남습니다. `editFeature`는 그 명령의 9절 매개변수만 바꿉니다
  (그 밖의 키는 그 경로에서 `CAD_SCHEMA`).
- **단위 변경.** `changeCadUnit`은 원의 반지름, `coordinate`·`distance`·`radius`·`diameter` 구속의 값,
  구멍 지름과 깊이, 작업면 오프셋도 버전 4 11절처럼 한 번의 반올림으로 바꿉니다. 각도는 바꾸지
  않습니다.
- **치수, 스케치 편집, 작업면.** `editDimensions(doc, values)`는 `<sketch>/<constraint>` 키로 치수 값을
  한 번의 적용으로 쓰며, 5절의 모든 종류를 다룹니다(치수가 아닌 구속은 그 경로에서 `CAD_SCHEMA`).
  `editSketch(doc, id, edit)`는 스케치의 평면을 바꾸고 개체를 더하거나 지우는 것을 한 작업으로 하며,
  개체를 지우면 그것을 가리키는 구속도 지웁니다. `addWorkplane`은 명시 작업면이나 면 위 작업면을
  `next_id`의 ID로 더합니다. `rebuildFromBlank(doc)`는 문서를 빈 문서에서 이 더하기 작업들로 다시
  재생하며, 그 시점에 `next_id`가 주는 ID는 `next_id`에서 받습니다. ID가 주어진 더하기 작업은 모두
  `next_id`를 그 ID의 정수 접미사 뒤로 넘기므로(`reserveIds`, 올리기와 같은 규칙, 버전 4 2절) 뒤에
  `next_id`에서 오는 ID가 그것을 되풀이할 수 없습니다.
