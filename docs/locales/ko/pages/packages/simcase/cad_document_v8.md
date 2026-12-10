# CAD 문서 버전 8: 셸, 패턴, 구배

[English](../../../../../packages/simcase/cad_document_v8.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 7](cad_document_v7.md)

**상태: 계획된 계약.** 이 문서는 Studio CAD 5단계의 둘째 부분(5b), 곧 가져오거나 만든 모든 바디의
셸, 패턴, 구배의 계약입니다. Studio와 CAD 작업기는 아직 버전 8을 읽거나 쓰지 않습니다. 10절의 갈래가
구현하고, 인수 사례는 갈래와 따로 등록합니다. 나중에 계약을 고칠 수 있습니다. 고치는 변경은 이 문서와
영어 문서, 영향을 받는 시험을 함께 고칩니다.

버전 8은 [버전 7](cad_document_v7.md)을 넓힙니다. 이 문서가 다시 적지 않은 규칙은 버전 7의 해당 절이
그대로 적용되며, 그것을 거쳐 버전 6, 5, 4도 적용됩니다. 버전 8이 더하는 것:

- 바디의 속을 일정한 벽 두께로 비우고 고른 면을 열어 두는 `shell` 피처;
- 바디의 앞선 피처를 직선을 따라, 축 둘레로, 또는 대칭 평면에 반복하고, 각 사본을 그 피처 자신의
  연산으로 같은 바디에 적용하는 `pattern` 피처;
- 바디의 면을 중립면을 기준으로 각도만큼 기울이는 `draft` 피처;
- 이 피처들이 만드는 면의 출처와 참조, 그리고 그 거부;
- 원뿔 위 면의 격자. 그래서 구배를 준 원통이 평면과 원통처럼 메시됩니다.

스윕과 로프트(5c단계), 가변 두께, 열린 면이 없는 닫힌 속 빔, 바디·필렛·가져오기의 패턴, 조립 구속,
과도 열, 줄 발열, 구조는 이 버전에 없습니다.

커널은 버전 7이 이름한 것(SolidCraft v0.55.0, `021f71592a29056834e713a49926b41980b15825`)입니다. 그
셸·구배 연산과 불리언이 아래 피처를 만듭니다. 커널은 자기가 실패하는 입력을 나열합니다(그 리비전의
`tests/KNOWN_FAILING_TESTS`). 6절이 그것을 어떻게 거부하는지 정합니다.

## 1. 문서

```json
{
  "format": "openphysics-cad",
  "version": 8,
  "name": "Heat sink",
  "unit": "mm",
  "next_id": 17,
  "files": [],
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
     "depth": 4, "flip": false},
    {"op": "sketch", "id": "sketch5", "plane": "wp4",
     "points": [{"id": "p6", "xy": [8, 10]}], "lines": [], "arcs": [],
     "circles": [{"id": "pin", "center": "p6", "r": 2}],
     "constraints": [{"id": "k7", "kind": "coordinate", "point": "p6", "axis": "x", "value": 8},
                     {"id": "k8", "kind": "coordinate", "point": "p6", "axis": "y", "value": 10},
                     {"id": "k9", "kind": "radius", "curve": "pin", "value": 2}]},
    {"op": "extrude", "id": "extrude10", "sketch": "sketch5", "body": "body3", "operation": "join",
     "depth": 20, "flip": false},
    {"op": "pattern", "id": "pattern11", "body": "body3", "features": ["extrude10"], "kind": "linear",
     "direction": {"plane": "XY", "axis": "x", "flip": false}, "spacing": 8, "count": 4},
    {"op": "draft", "id": "draft12", "body": "body3", "angle": 2, "neutral": "wp4", "flip": false,
     "faces": ["body3/extrude10/sketch5/side/pin", "body3/pattern11/1/extrude10/sketch5/side/pin"]},
    {"op": "sketch", "id": "sketch13", "plane": "XY",
     "points": [{"id": "e", "xy": [60, 0]}, {"id": "f", "xy": [90, 0]},
                {"id": "g", "xy": [90, 20]}, {"id": "h", "xy": [60, 20]}],
     "lines": [{"id": "l1", "start": "e", "end": "f"}, {"id": "l2", "start": "f", "end": "g"},
               {"id": "l3", "start": "g", "end": "h"}, {"id": "l4", "start": "h", "end": "e"}],
     "arcs": [], "circles": [],
     "constraints": [{"id": "anchor", "kind": "fixed", "point": "e"},
                     {"id": "align-l1", "kind": "horizontal", "line": "l1"},
                     {"id": "align-l2", "kind": "vertical", "line": "l2"},
                     {"id": "align-l3", "kind": "horizontal", "line": "l3"},
                     {"id": "align-l4", "kind": "vertical", "line": "l4"},
                     {"id": "box-width", "kind": "length", "line": "l1", "value": 30},
                     {"id": "box-depth", "kind": "length", "line": "l2", "value": 20}]},
    {"op": "extrude", "id": "extrude14", "sketch": "sketch13", "body": "body15", "operation": "new",
     "depth": 15, "flip": false},
    {"op": "shell", "id": "shell16", "body": "body15", "thickness": 1.5,
     "open": ["body15/extrude14/sketch13/end"]}
  ],
  "materials": [{"id": "mat-al", "name": "Aluminium", "thermal_conductivity": 167}],
  "bodies": [{"body": "body3", "material": "mat-al"}, {"body": "body15", "material": "mat-al"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc-base", "kind": "fixed_temperature", "kelvin": 350,
     "faces": ["body3/extrude2/sketch1/start"], "unresolved": []},
    {"id": "bc-pin", "kind": "convection", "coefficient": 25, "ambient_kelvin": 293.15,
     "faces": ["body3/pattern11/3/extrude10/sketch5/side/pin"], "unresolved": []}
  ]
}
```

판 `body3`에는 핀(`extrude10`) 하나와 그 사본 셋이 x를 따라 8 mm 간격으로 있습니다(사본 1–3, 4절).
구배는 원래 핀과 사본 1을 판의 윗면(`wp4`)을 기준으로 2도 기울입니다. 구배의 `faces`와 셸의 `open`은
사본의 면을 가리킬 수 있습니다. `body15`는 벽 1.5 mm로 셸한, 위가 열린 상자입니다. 대류 조건은 사본
3의 핀 위에 있습니다.

다른 키와 그 순서는 버전 7 1절의 것이고, 새 명령마다 키는 보인 순서로 씁니다(4절). 보인 키는 모두
필수입니다. 읽는 쪽은 모든 단계에서 모르는 키와 지원보다 새 `version`(`CAD_VERSION_NEWER`)을
거부합니다. `pattern`, `draft`, `shell` 명령과 사본 3 위의 조건을 빼면, 이 문서는 버전 7로서 버전 7
읽기를 그대로 통과합니다.

## 2. 식별자

버전 7 2절이 적용됩니다. 새 피처는 접두사 `shell`, `pattern`, `draft`를 쓰고, `next_id`에서 ID를
받습니다.

## 3. 방향, 축, 평면

패턴과 구배는 문서에 이미 있는 평면과 면으로 방향을 가리킵니다. 그래서 면에 붙은 작업면이나 면에서
얻은 방향은 치수가 바뀌면 그것을 따라갑니다(버전 5 4절).

- **평면**은 문자열입니다. 내장 평면(`XY`, `YZ`, `ZX`)이나 작업면 ID입니다. 대칭의 `plane`과 구배의
  `neutral`은 평면입니다;
- **방향**은 두 키 집합 가운데 정확히 하나를 가진 객체이며, 이 순서로 씁니다(빠지거나 모르거나 섞인
  키는 `CAD_SCHEMA`):
  - `{"plane", "axis", "flip"}`: 평면의 `x_axis`, `y_axis`, `normal`(`axis` `"x"`, `"y"`, `"normal"`;
    다른 값은 `CAD_SCHEMA`)이며, `flip`이 참이면 뒤집습니다;
  - `{"face", "flip"}`: 면 참조이며, `flip`이 참이면 뒤집습니다. 평면 면은 바깥 법선을 줍니다. 원통이나
    원뿔 위의 면은 그 축을 주며, 방향은 면을 만든 피처가 정합니다. 돌출의 옆면은 돌출 방향(그 `flip`
    적용), 회전의 옆면은 회전축 방향, 구멍의 벽은 뚫는 방향입니다. 가져온 면은 커널의 곡면 축 방향이며,
    파일이 바뀌면 뒤집힐 수 있습니다. 다른 종류의 면은 `CAD_PLANE_FACE`입니다;
- **축**은 같은 두 형태를 가지며, 선 위에 놓인 방향입니다. 첫 형태는 평면의 원점을 지나고, 둘째 형태는
  면의 곡면 축 위에 놓입니다(그래서 원형 패턴이 구멍이나 돌기의 축을 중심으로 돌 수 있습니다. 평면 면은
  축이 없어 `CAD_PLANE_FACE`입니다). `flip`은 축을, 따라서 오른손 회전의 방향을 뒤집습니다.

**참조와 순서.** 여기서(`direction`, `axis`, `plane`, `neutral`에서) 가리키는 작업면은 있어야 하고
(`/commands/<i>/direction/plane`, `/commands/<i>/axis/plane`, `/commands/<i>/plane`,
`/commands/<i>/neutral`에서 `CAD_ID_UNKNOWN`), 그 `on_face`의 피처는 이 명령보다 앞에 와야 합니다
(`/commands/<i>`에서 `CAD_FEATURE_ORDER`). 버전 5 14절의 스케치 평면과 같습니다. `face`는 읽는 쪽이 그
피처 부분이 이 명령 앞의 명령을 가리키는지 검사하고(버전 7 6절처럼 `/commands/<i>`에서
`CAD_FEATURE_ORDER`), 작업기는 그 앞의 명령이 만든 모델에서 면을 찾습니다
(`/commands/<i>/direction/face`나 `/commands/<i>/axis/face`에서 `CAD_REF_UNRESOLVED`).

이 버전에서 여기의 `face`와 작업면의 `on_face`는 패턴 사본의 면, 셸의 안쪽 벽, 구배를 준 면을 가리킬 수
없습니다. 작업기는 그 경로(또는 `/workplanes/<i>/on_face`)에서 `CAD_PLANE_FACE`로 거부합니다. 구배의
`faces`와 셸의 `open`은 그런 면을 가리킬 수 있습니다(4절). 병합 면은 참조가 없으므로(버전 5) 여기서
가리킬 수 없습니다(`CAD_REF_UNRESOLVED`). 면 묶음(버전 7 5절)은 모든 면이 같은 방향을 줄 때만(띠로
나뉜 원통) 방향을 주고, 아니면 `CAD_PLANE_FACE`입니다.

**의존.** 여기서 작업면이나 면을 가리키는 명령은 그 작업면과 면의 피처를 참조합니다. 어느 쪽을 지워도
`CAD_FEATURE_IN_USE`이고 그 명령이 `params.dependents`에 들어갑니다. 작업면과 그것을 처음 가리키는
피처는 기록 항목 하나로 더할 수 있습니다. 모서리 방향은 이 버전에 없습니다.

## 4. 셸, 패턴, 구배 피처

| 명령 | 필드 | 효과 |
|---|---|---|
| `shell` | `body`, `thickness`, `open` | `body`를 안쪽으로 일정한 `thickness`의 벽만 남기고 비우며, `open`의 면(하나 이상)을 지워 속 빈 곳이 그 면으로 열리게 함 |
| `pattern` | `body`, `features`, `kind`, 그리고 종류마다 아래 필드 | `features`의 각 피처를 순서대로 각 사본 위치에서 반복함. 사본 `k`(1부터 `count` − 1까지)는 사본의 배치만큼 옮긴 피처의 도구를 피처 자신의 연산으로 `body`에 적용함. `count`는 원본(사본 0)을 포함함 |
| `draft` | `body`, `faces`, `neutral`, `angle`, `flip` | `faces`의 각 면을 `neutral` 평면과의 교선을 축으로 `angle`도 기울임. 당기는 방향은 중립면의 법선이며 `flip`이면 반대. `flip`이 거짓이면 바디는 중립면에서 당기는 방향으로 갈수록 좁아짐(아래) |

**패턴 종류.**

| `kind` | 필드 | 사본 `k` |
|---|---|---|
| `linear` | `direction`(3절), `spacing`, `count` | `direction`을 따라 `k × spacing`만큼 옮김 |
| `circular` | `axis`(3절), `angle`, `count` | `axis`를 중심으로 오른손 방향으로, `angle`이 360이면 `k × 360 / count`도(사본이 한 바퀴에 고르게), 아니면 `k × angle / (count − 1)`도 돌림. 그래서 마지막 사본이 `angle`에 놓임 |
| `mirror` | `plane`(3절, 문자열) | 평면에 대칭으로 비춤. `count`는 쓰지 않으며(쓴 `count`는 `CAD_SCHEMA`) 2임 |

사본은 표의 순서로(방향을 따라 거리가 커지는 순, 축 둘레 각도가 커지는 순; 대칭 사본은 1) `k` = 1부터
`count` − 1까지 번호를 매깁니다. 원래 피처는 사본 0이며 참조에 쓰지 않습니다. `direction`, `axis`,
`plane`, `spacing`, `angle`을 고쳐도 모든 사본의 `k`가 유지되고, `count`를 고치면 끝에서 사본을 더하거나
뺍니다.

**키.** 쓰는 쪽은 이 순서로 키를 쓰고, 읽는 쪽은 이 키만 받습니다(`CAD_SCHEMA`).

| 명령 | 키 |
|---|---|
| `shell` | `op`, `id`, `body`, `thickness`, `open` |
| `pattern` `linear` | `op`, `id`, `body`, `features`, `kind`, `direction`, `spacing`, `count` |
| `pattern` `circular` | `op`, `id`, `body`, `features`, `kind`, `axis`, `angle`, `count` |
| `pattern` `mirror` | `op`, `id`, `body`, `features`, `kind`, `plane` |
| `draft` | `op`, `id`, `body`, `angle`, `neutral`, `flip`, `faces` |

**필드.**

- `thickness`, `spacing`은 문서 단위의 길이로, 변환 뒤 10⁻³–10³ mm(`CAD_RANGE`)이며 단위 변경 때 크기가
  바뀝니다. 구배의 `angle`은 0.1–45도, 원형 패턴의 것은 1–360도(`CAD_RANGE`)이며, 각도는 크기가
  바뀌지 않습니다. 셸의 `thickness`는 양수이고 안쪽으로 비웁니다. 셸은 `open` 면이 하나 이상입니다(닫힌
  속 빔은 이 버전에 없음). 라운드 반지름에 가깝거나 그보다 큰 두께는 거부될 수 있습니다(`CAD_SHELL`
  `kernel`).
- `count`는 2–64의 정수입니다(`CAD_RANGE`). 패턴은 (`count` − 1) × (`features`의 수)번, 대칭은 1 ×
  (`features`의 수)번 피처 적용을 만듭니다. 예를 들어 `count` 64는 피처 하나로 63번, 둘로 126번입니다.
  한 문서의 패턴은 모두 합쳐 최대 256번을 만듭니다. 읽는 쪽은 명령 순서로 더해 가다가 256을 넘기는 패턴을
  `/commands/<i>`에서 `CAD_PATTERN` `limit`으로 거부하며, `params`는 `{"applications", "limit"}`
  (`applications`는 그 패턴까지 더한 합계)입니다.
- `open`과 `faces`는 면 참조 1–128개를 담고 같은 것이 두 번 없습니다(`CAD_SCHEMA`). 읽는 쪽은 각각의
  피처 부분이 이 명령 앞의 명령을 가리키는지 검사합니다(버전 7 6절처럼 `/commands/<i>`에서
  `CAD_FEATURE_ORDER`). 작업기는 풀리지 않는 면(`/commands/<i>/faces/<j>`나 `/commands/<i>/open/<j>`에서
  `CAD_REF_UNRESOLVED`)이나 다른 바디 위의 면(`CAD_SHELL`이나 `CAD_DRAFT` `body`, 6절)을 거부합니다. 패턴
  사본의 면, 안쪽 벽, 구배를 준 면을 가리킬 수 있습니다.
- `features`는 피처 ID 1–64개를 담고 같은 것이 두 번 없습니다(`CAD_SCHEMA`). 각각은 `operation`이
  `join`, `cut`, `intersect`인 `extrude`나 `revolve`, 또는 `hole`이며, 패턴보다 앞서 같은 `body`에 만든
  것이어야 합니다(아니면 `CAD_PATTERN` `feature`, `params`
  `{"reason": "feature", "feature": <id>, "cause": "kind" | "new" | "body"}`). 패턴의 패턴, 필렛·모따기·면
  편집·셸·구배·가져오기의 패턴은 이 버전에 없습니다.
- 각 피처는 그 `body`를 바꾸며, 그 바디는 앞선 `new` 피처나 가져오기가 만들고 소비되지 않았어야 합니다
  (버전 5 6절처럼 `{body, consumed_by}`와 함께 `CAD_FEATURE_ORDER`). 고칠 수 있는 필드는 `body`와
  `kind`를 뺀 모든 필드입니다.
- 패턴이 가리키는 피처, 그리고 셸의 `open`이나 구배의 `faces`가 그 면을 가리키는 피처는 모든 편집에서
  계속 검사합니다. 패턴된 피처의 `operation`을 `new`로 바꾸거나 그 `body`를 바꾸면 `CAD_PATTERN`
  `feature`(`params.cause` `new`나 `body`)이고, 그 피처를 패턴·셸·구배의 자리나 그 뒤로 옮기면
  `CAD_FEATURE_ORDER`, 지우면 `CAD_FEATURE_IN_USE`이며 패턴·셸·구배가 `params.dependents`에 들어갑니다.
  뒤 명령은 다른 면처럼 패턴된 피처의 면도 가리킬 수 있습니다(필렛, 구배).

**구배 방향.** `faces`의 각 면은 경첩선, 곧 중립면과 만나는 선을 축으로 돕니다. `flip`이 거짓이면 구배를
준 각 면은 중립면에서 당기는 방향으로 갈수록 안쪽으로 기웁니다. `XY` 위의 20 × 10 × 5 mm 상자에 중립면
`XY`(z = 0), 당기는 방향 +z, tan θ = 1/10이면 윗면은 19 × 9 mm이고 부피는 2780/3 mm³입니다. 이것이
부호를 정의하며, 작업기가 커널을 그에 맞춥니다. 작업기의 측정도 맞습니다. 그 상자의 x = 20 옆면만 5도
기울이면 1000 − ½ · 5² · tan 5° · 10 = 989.064 mm³입니다. 당기는 방향을 품지 않는 면(그 방향과 평행하지
않은 면)은 `CAD_DRAFT` `pull`로, 중립면과 만나지 않는 면은 `CAD_DRAFT` `neutral`로 거부하며(6절), 둘 다
커널을 돌리기 전에 작업기가 검사합니다. 중립면이 당기는 방향을 따라 면이 걸친 범위 안에(양 끝 포함)
있으면 면이 중립면과 만난다고 합니다. 구배를 준 면끼리 만나는 각도(상자의 네 옆면 모두에 구배를 주었는데
상자가 2 × 높이 × tan θ보다 좁은 경우 등)는 커널이 거부합니다(`CAD_DRAFT` `kernel`).

각 피처의 커널 결과는 연결된 닫힌 솔리드 하나여야 합니다(버전 5 불리언처럼 `empty`, `disconnected`).
빼기나 구멍 도구가 바디와 만나지 않는 패턴 사본은 그대로 적용되어 아무것도 바꾸지 않습니다. `join`
도구가 바디에 닿지 않는 사본은 바디를 조각내므로 `disconnected`로 거부합니다. 관통 구멍의 사본은 사본
위치에서 바디를 관통합니다. 작업기는 사본 도구의 크기를 원래 구멍이 있는 곳이 아니라 그 위치에서
정합니다.

작업기는 한 피처의 사본들을 불리언 하나로 적용합니다. 옮긴 도구들을 합치고, 그 합을 피처의 연산으로
적용하고 바디를 한 번 검사하며, 각 면을 두 이력을 거쳐 그 사본까지 추적합니다. 서로 만나는 사본의
도구는 합칠 때 병합되며, 그 병합 면은 5절처럼 참조가 없습니다. 커널이 합친 단계를 거부하면 작업기는
사본을 하나씩 적용해 처음 거부되는 사본을 알려 줍니다(`params.copy`).

## 5. 면 출처와 참조

버전 7 5절의 문법을 넓힙니다.

| 피처 | 참조 | 출처(작업기 프로토콜 7) |
|---|---|---|
| shell | `<body>/<shell>/inner/<face reference without its body>` | `<shell>/inner/<source>` |
| pattern | `<body>/<pattern>/<k>/<face reference without its body>` | `<pattern>/<k>/<source>` |

패턴 사본의 면, 안쪽 벽, 구배를 준 면은 이 버전에서 작업면의 `on_face`나 방향의 `face`가 될 수
없습니다(`CAD_PLANE_FACE`, 3절).

- **셸.** 각 안쪽 벽은 바깥 면 하나의 오프셋이며, 그 면의 출처를 `<shell>/inner/` 아래에 받습니다.
  1절에서 `body15/extrude14/sketch13/side/l2`의 안쪽 벽은 `body15/shell16/inner/extrude14/sketch13/side/l2`
  입니다. 바깥 면마다 안쪽 벽이 하나 있고, 참조가 없는 바깥 면은 참조가 없는 안쪽 벽을 줍니다. 바깥 면은
  출처를 유지합니다. 커널은 `open`의 면을 벽이 열린 곳과 만나는 테두리 고리로 `Modified`되었다고
  알립니다. 작업기는 그 면의 출처를 버리므로 고리에는 참조가 없고, 열린 면 위의 조건은 이유 `deleted`로
  `unresolved`가 됩니다. 커널이 새로 만든 면(오목한 모서리의 블렌드)은 출처가 없습니다.
- **패턴.** 피처의 사본 `k`가 만드는 면은 원래 피처가 만드는 면의 출처를 `<pattern>/<k>/` 아래에
  받으므로, 모든 사본의 면이 자기 참조를 가집니다. 출처와 참조는 따로, 각자의 꼬리로 씁니다. 1절에서
  출처 `pattern11/2/sketch5/circle/pin`은 참조가 `body3/pattern11/2/extrude10/sketch5/side/pin`인
  면입니다. 원본의 묶음(버전 7 5절)은 각 사본에서도 같은 개수의 묶음입니다. 사본끼리 또는 바디와
  병합되는 면(서로 닿는 같은 평면의 면, 예를 들어 판 위 돌기 사본의 끝 덮개)은 원래 피처의 면과 똑같이
  버전 5를 따릅니다. 병합 면은 출처를 모두 나열하고 참조가 없습니다. 패턴은 피처를 가리키고 패턴은
  가리키지 않으므로, 참조에는 `<pattern>/<k>` 부분이 많아야 하나입니다. 읽는 쪽과 작업기는 참조의
  부분을 ID의 모양이 아니라 둘째 부분이 가리키는 명령의 `op`로 구별합니다. ID에는 접두사가 필요
  없습니다(버전 4 2절).
- **구배.** 구배를 준 면은 `Modified`이고 출처를 유지합니다. 그 옆에서 그것으로 잘린 면도 출처를
  유지합니다. 구배는 새 면을 만들지 않습니다.

그다음은 버전 5와 7 규칙이 적용됩니다. 면은 출처가 정확히 하나이고 다른 면이 그 출처를 갖지 않을 때만
참조를 가집니다. 묶음(버전 7 5절)은 그 면들이 1:1로 유지되는 동안 참조를 유지합니다. 커널이 어떤
단계에 정확한 이력을 알려 주지 않으면 작업기는 `CAD_WORKER` `history`로 거부합니다.

**변경 기록.** `changeRecord`는 버전 5–7 규칙(버전 5 9절의 구조 규칙이 먼저, 그다음 출처)을 유지하고
아래 사본 규칙을 더합니다. 원래 피처의 면 위 조건은 사본으로 넓혀지지 않고, 사본 위의 조건도 원본이나
다른 사본으로 넓혀지지 않습니다. 각 사본의 면과 각 안쪽 벽은 자기 참조로 조건을 받습니다. 위치로 면에
무엇을 놓지 않으므로, 조건이 엉뚱한 면에 놓이지 않습니다.

- **사본과 안쪽 벽은 원본을 따릅니다.** 구조 규칙이 피처 `f`에 대해 내는 모든 항목(돌출 윤곽, 구멍 점,
  회전 곡선, 다른 바디로 옮기기)은 같은 변경 기록에서 `f`의 사본마다 되풀이됩니다.
  `{"from": [X], "to": [Y]}`는 `k`마다 `{"from": [<body>/<pattern>/<k>/X'], "to": [<body>/<pattern>/<k>/Y']}`를
  주며, `X'`과 `Y'`은 바디 부분을 뺀 `X`와 `Y`입니다. 셸의 안쪽 벽도 같습니다. `<body>/<shell>/inner/X'`에서
  `<body>/<shell>/inner/Y'`로 갑니다. 면이 모두 끝나는(지워지거나 다른 스케치·바디·연산으로 다시 만들어지는)
  피처는 그 사본과 안쪽 벽도 끝냅니다.
- **패턴 편집.** `spacing`, `angle`, `direction`, `axis`, `plane`을 고치면 모든 사본 `k`와 그 조건이
  유지됩니다. `count`를 늘리면 끝에 조건 없는 사본이 더해지고, 줄이면 없어진 사본의 면은 후속이
  없습니다(규칙 2, `deleted`). `features`에서 피처를 빼면 그 사본도 마찬가지이고, 더하면 조건 없는 사본이
  더해지며, `features`의 순서를 바꾸면 어떤 참조도 바뀌지 않습니다.
- **셸 편집.** `thickness`를 고치면 안쪽 벽과 그 조건이 유지됩니다. `open`에 더한 면은 후속이
  없고(`deleted`) 그 안쪽 벽도 그렇습니다. `open`에서 뺀 면은 버전 5–7 참조와 안쪽 벽을 가지고 돌아오며,
  둘 다 조건이 없습니다. 바깥 면은 조건을 유지합니다.
- **구배 편집.** 구배는 면과 그 조건을 유지합니다. `faces`에서 면을 빼도 그 면을 유지합니다(더는
  기울어지지 않습니다).

**면 끌기.** 버전 7 끌기는 그대로입니다. 셸의 안쪽 벽과 패턴 사본의 면은 끌지 않습니다. 그 끌기는 고칠
치수를 알려 줍니다(셸의 `thickness`, 패턴의 `spacing`이나 `angle`; 대칭 사본의 면은 패턴의 `plane`).
구배를 준 면은 출처의 끌기를 유지하며, 구배의 `angle`은 자기 행에서 고칩니다.

## 6. 거부

새 코드는 `/commands/<i>`에서 `params.reason`과 함께 줍니다.

| 코드 | 이유 | 언제 |
|---|---|---|
| `CAD_SHELL` | `too_thick` | 커널이 벽이 바디 안에 자리를 남기지 않는다고 알림. 다른 `params` 없음(작업기는 맞는 두께를 찾지 않음) |
| `CAD_SHELL` | `kernel` | 커널이 셸을 거부함(열린 면 아래에서 두 원통이 교차하는 곳에 오프셋 고리의 틈이 생기는 경우 등). `params.faces`는 커널이 관련 면을 알려 줄 때 그 면들의 참조, 아니면 생략 |
| `CAD_SHELL` | `body` | `open`의 면이 다른 바디 위에 있음. `params.face` |
| `CAD_PATTERN` | `feature` | 패턴이 반복할 수 없는 `features`의 피처(4절). `params` `{"reason": "feature", "feature", "cause"}`, `cause`는 `kind`, `new`, `body`(버전 7에서 `CAD_IMPORT` `hash`가 `params.field`를 받듯 `reason`은 한 가지 뜻을 유지함) |
| `CAD_PATTERN` | `limit` | 4절. `params` `{"reason": "limit", "applications", "limit"}` |
| `CAD_PATTERN` | `kernel` | 커널이 사본을 거부함. `params` `{"copy", "feature"}`는 사본의 `k`와 피처 ID |
| `CAD_DRAFT` | `pull` | `faces`의 면이 당기는 방향을 품지 않음(위 덮개처럼 그 방향과 평행하지 않음). 커널 전에 작업기가 검사. `params.face` |
| `CAD_DRAFT` | `neutral` | `faces`의 면이 중립면과 만나지 않음. 커널 전에 작업기가 검사. `params.face` |
| `CAD_DRAFT` | `kernel` | 커널이 구배를 거부함. `params.face`는 작업기가 면을 알 수 있을 때만, 아니면 생략 |
| `CAD_DRAFT` | `body` | `faces`의 면이 다른 바디 위에 있음. `params.face` |
| 셋 모두 | `empty`, `disconnected` | 결과가 비었거나 조각으로 나뉨. 패턴이면 `params` `{"copy", "feature"}`는 그렇게 된 첫 적용의 것 |

작업면의 `on_face`나 방향의 `face`로 가리킨 사본의 면, 안쪽 벽, 구배를 준 면은 버전 5 코드
`CAD_PLANE_FACE`입니다(3절).

`kernel` 거부는 커널의 영어 문장 `params.message`를 가집니다. Studio는 모든 거부 문구를 코드와 그 밖의
`params`로 만듭니다.

## 7. 메시

버전 7 8절이 적용되며, 하나가 바뀝니다. **원뿔 위의 면**은 버전 7 8절의 격자로 표본하되, 격자를 원뿔을
펼친 매개변수 평면에 깔고, 삼각형 크기와 Delaunay flip 규칙은 같습니다. 구·토러스 위의 면과
`other`·`bspline` 종류의 면은 버전 6 표본을 유지합니다.

요청한 크기의 절반쯤보다 얇은 벽은 그 두께 정도 크기의 사면체로 메시됩니다. 메셔가 맞은편 벽이 침범하는
패싯을 세분하기 때문이며, 그 개수는 대략 (크기 / 두께)²로 늘어납니다. 메시 전 추정은 국부 두께(한 바디의
마주 보는 패싯 사이 거리)로 이것을 세므로, 요소 한도를 넘는 모델은 메시 전에 거부합니다
(`CAD_MESH_LIMIT`). 크기와 곡선 허용오차에 대한 버전 6과 7 규칙은 그대로이고, 5a단계 사례의 K2 품질 하한이
적용됩니다. 인수 사례는 얇은 셸과 사본이 많은 패턴의 사면체 수와 시간을 등록합니다.

## 8. 작업기 프로토콜 7

프로토콜 7은 프로토콜 6의 요청과 응답을 그대로 두고 `shell`, `pattern`, `draft` 단계, 그 출처(5절)와
거부(6절), 원뿔 격자(7절)를 더합니다. Studio와 Python 쪽은 이전처럼 프로토콜 7과 고정된 커널 리비전을
확인합니다.

## 9. 결과와 호환

**결과.** 버전 8 문서의 실행은 버전 8 문서를 품은 `cad-steady-heat-v3` 기록을 저장합니다. `-v3` 판독기는
버전 6–8의 내장 문서를 받고 각각을 그 버전의 규칙으로 검사합니다. 버전 1–5 문서의 실행은 버전 8로 올린
문서를 품습니다.

**호환.**

- **읽기.** 읽는 쪽은 버전 1–8을 받습니다. 버전 7 파일은 먼저 버전 7 문법으로 검사한 뒤(그 안의
  `shell`, `pattern`, `draft` 명령은 `CAD_SCHEMA`) 올립니다. `version`이 8이 됩니다. 다른 것은 바뀌지
  않습니다. 버전 1–6은 버전 7 11절대로 먼저 버전 7로 올립니다.
- **한도.** 버전 7의 한도는 그대로입니다. 파일 텍스트를 뺀 문서는 131 072바이트(`CAD_SIZE`), 파일은
  10 MiB(`CAD_IMPORT` `size`)입니다.
- **저장**은 버전 8로 씁니다. 올린 파일은 원본과 같은 측정값, 참조, 조건, 메시 키로 재생됩니다. 다만
  원뿔 위의 면은 이제 격자로 표본하므로 그런 면이 있는 모델은 새 메시 키를 받습니다.
- **이전 Studio**는 버전 7까지만 읽고 버전 8을 `CAD_VERSION_NEWER`로 거부합니다.

코드를 더하는 변경은 두 언어의 6절에 그 코드를 더합니다.

## 10. 누가 무엇을 바꾸나

| 갈래 | 맡는 것 | 내놓는 것 |
|---|---|---|
| A — 스키마와 편집 | A 갈래의 버전 7 파일 | 버전 8 읽기·검증·저장; 버전 7에서 올리기; 필드, 범위, 패턴 한도, 3절의 평면·방향 참조를 갖춘 세 명령; 패턴된 피처, 가리키는 면, 가리키는 작업면을 통한 `CAD_FEATURE_IN_USE`(`featureDependents`); 5절의 변경 기록 사본 규칙(`changeRecord`); 사본과 안쪽 벽의 면 이름(`cadFaceLabel`); 오라클의 `upgrade_v7` |
| B — 작업기 | `tools/studio_cad/`(새 `shell.rs` 또는 `blend.rs`의 단계, `features.rs`의 패턴 단계, `faces.rs`) | 프로토콜 7; 정확한 면 이력과 5절 출처를 가진 셸·패턴·구배 단계; 6절 거부; 3절의 면 방향; 패턴 사본을 합친 도구의 불리언 하나로 적용하기(4절), 그리고 점이 여럿인 버전 7 구멍 단계를 같은 결과와 출처로 같은 합친 불리언으로 옮기기; C 갈래 원뿔 격자의 검토. 또한 조사로만: 더 새로운 SolidCraft 릴리스가 5a단계 사례 U7을 복구하고 W3의 넓이를 등록된 허용오차 안에서 계산하는지(이 버전에서 고정 변경 없음) |
| C — 메시, 풀이, 서버 | `cad_mesh.py`, `cad_heat.py`, `cad_replay.py`, `model3d_api.py` | Python의 프로토콜 7; 버전 8까지 이어지는 버전 1–5 실행의 메모리 안 올리기(`cad_heat.py`의 `upgrade_v6`가 현재 버전을 확인); 국부 두께로 하는 메시 전 추정(7절); 등록된 개수·시간·K2 하한으로 얇은 벽과 사본이 많은 패턴의 메시·열해석, 그리고 B 갈래 단계 위에서 사본이 많은 모델의 전체 재생 시간(11절 질문 5); `tools/studio_cad/sample.rs`와 `lattice.rs`의 원뿔 경로에 7절의 원뿔 격자(점 수가 같은 줄과 엇갈린 위상으로, 이웃한 줄의 네 점이 한 원 위에 놓이지 않게). 이것으로 5a단계의 meshloom sliver 열린 항목도 닫음 |
| D — Studio | D 갈래의 버전 7 파일 | 피처 트리에서 셸(열린 면), 패턴(피처, 종류, 방향·축·평면, 사본 미리 보기), 구배(면, 중립면, 각도) 편집. 후보 문서를 재생해 미리 보여 줌(적용 전에는 아무것도 기록하지 않음); 5절의 끌기; 새 거부의 영어·한국어 문구 |

A와 C 갈래는 함께 착지합니다. 읽는 쪽이 버전 8로 옮겨 갈 때 Python 쪽의 메모리 안 올리기와 현재 버전
검사도 함께 옮겨야 합니다.

인수 사례와 그 독립 기대값은 네 갈래와 따로, 구현 전에 등록합니다. 이 문서가 버전 7 기대를 바꾸는 시험과
문서(원뿔 위 면이 있는 모델의 메시 키)는 그 변경을 착지시키는 갈래가 이유를 적은 별도 커밋에서 고칩니다.

## 11. 검토 답변

갈래들은 이 문서가 착지하기 전(12-10)에 이 질문들에 답했습니다. 답으로 정한 규칙은 적힌 절에 있습니다.
열린 면이 없는 닫힌 속 빔과 바디 전체의 떨어진 사본은 이 버전에 없습니다(패턴은 피처를 반복하므로,
바디에 닿지 않는 `join` 사본은 `disconnected`입니다).

1. **셸 이력(B).** 바깥 면은 `Modified`이고, 각 안쪽 벽은 오프셋으로 바깥 면 하나에서 `Generated`되며
   바깥 면마다 하나입니다. 열린 면은 테두리 고리로 `Modified`되고, 작업기는 그 고리의 출처를
   버립니다(5절).
2. **셸 `too_thick`(B).** 커널은 안에 자리가 없는 벽을 정해진 오류로 거부합니다(위가 열린 20 × 10 × 5
   상자에서 4.99까지의 모든 두께는 부피 1000 − (20 − 2t)(10 − 2t)(5 − t)로 만들어지고, 5는 거부됨).
   그래서 작업기는 `too_thick`과 `kernel`을 구별합니다. 가장 큰 두께를 찾으면 큰 가져온 바디에서 시도마다
   몇 초가 걸릴 수 있으므로 `too_thick`은 두께를 주지 않습니다(6절).
3. **패턴 도구(B).** 작업기는 각 피처의 도구 솔리드를 그 출처와 함께 두고, 옮긴 도구는 원본과 같은
   이력을 알립니다(판 위 방열핀 사본: 원본처럼 네 면이 유지되고 두 면이 판의 같은 평면 면과 병합됨).
   그래서 5절의 사본 출처는 정확합니다. 대칭은 커널의 반사가 있는 배치를 쓰고, 관통 구멍의 사본은 그
   위치에서 크기를 정합니다(4절).
4. **구배 경첩선(B).** 각 면은 중립면과의 선을 축으로 돕니다(4절). 면이 중립면에 모서리로만 닿을 때도
   그렇습니다(z = 0의 상자에서 확인). 구배를 준 면과 이웃 면은 `Modified`이고 새 면은 없습니다. 당기는
   방향을 품지 않는 면(위 덮개 등)은 `CAD_DRAFT` `pull`, 중립면과 만나지 않는 면은 `CAD_DRAFT`
   `neutral`입니다(6절).
5. **패턴 한도(B, C, E).** 패턴마다 사본 64개, 문서마다 적용 256번은 그대로입니다. 버전 7 구멍 단계처럼
   사본마다 불리언 하나와 매번 유효성 검사로 적용하면 비용이 사본 수의 제곱으로 늘어납니다(C 갈래: 구멍
   64, 144, 256개에 작업기 재생 11.8, 55.5, 156초, 20초 한도를 넘음). 합친 도구의 불리언 하나로
   적용하면(4절) 100 × 100 × 5 mm 판의 관통 구멍 16, 64, 256개에 커널 불리언 0.10, 0.39–0.50,
   1.78–1.89초가 걸리고(B 갈래, 같은 부피), 모든 사본의 면이 자기 사본으로 추적됩니다. C 갈래는 B 갈래
   단계 위에서 사본이 많은 모델의 전체 재생(면 표와 표시 메시)을 재고, 인수 사례가 그 시간을
   등록합니다.
6. **사본 참조(A).** 어휘 충돌은 없습니다. 버전 5–7의 모든 참조에서 둘째 부분은 면을 만든 명령이고 ID는
   유일하므로, 읽는 쪽과 Studio는 ID 접두사나 마디의 위치가 아니라 그 명령의 `op`로 나눠 처리합니다.
   그러면 `pattern`이나 `shell` 참조는 `<body>/<feature>/<k or inner>/<tail>`로 읽고, 꼬리는 같은
   규칙으로 읽는, 바디를 뺀 참조입니다. 변경 기록에는 규칙이 필요하며, 이제 5절에 있습니다.
7. **면 방향(B).** 작업기는 각 피처의 틀(돌출의 평면과 `flip`, 회전의 축, 구멍의 평면)을 두므로 면의
   출처에서 3절의 방향을 줍니다. 가져온 면은 커널의 축을 줍니다. 병합 면은 참조가 없어 가리킬 수
   없고(`CAD_REF_UNRESOLVED`), 면 묶음은 모든 면이 같은 방향을 줄 때만 방향을 주며 아니면
   `CAD_PLANE_FACE`입니다.

## 12. 구현 노트

위 규칙을 구현이 어떻게 읽는지 적은 노트입니다. 구현하는 갈래가 더합니다.

- **읽기와 쓰기(A 갈래).** `workspace-cad-schema.mjs`(Studio)와 `tools/studio_cad/document.rs`(작업기)는
  같은 검사와 같은 올림을 적용하고, 문서 오류마다 같은 코드, 포인터, `params`를 줍니다
  (`tests/simcase/studio_cad_schema.cjs`). 버전 7 파일은 먼저 버전 7 문법으로 검사하고(`shell`, `pattern`,
  `draft` 명령은 그 `op`에서 `CAD_SCHEMA`), 그다음 버전만 8이 됩니다. 한 객체에 모르는 키가 둘 이상이면
  거부가 가리키는 키는 읽기마다 다를 수 있습니다(Studio는 쓴 순서의 첫 키, 작업기는 정렬 순서의 첫 키).
  오류 코드는 같습니다. 버전 7부터 있던 성질이며 이 문서의 규칙을 바꾸지 않습니다.
- **검사 순서.** 패턴의 `kind`를 키보다 먼저 검사하므로(`/kind`에서 `CAD_SCHEMA`) 다른 종류의 키는 모르는
  키로 거부됩니다. 명령 안의 형식은 키 순서대로입니다. 셸은 `thickness` 다음 `open`, 구배는 `angle`,
  `flip`, `faces`, 패턴은 `features` 다음 방향이나 축(키, `axis`, `flip`), `spacing`이나 `angle`,
  `count`입니다. 참조는 ID 다음에 명령마다 검사합니다. 바디(만들어졌고 소비되지 않음), 셸의 열린 면이나
  구배의 면(각각의 피처 부분이 이 명령 앞), 구배의 중립면과 각도 또는 셸의 두께 순입니다. 패턴은 각
  피처를 차례로(패턴 앞에 있는 명령: `/features/<k>`에서 `CAD_ID_UNKNOWN`이나 `CAD_FEATURE_ORDER`, 그다음
  `cause` `kind`, `new`, `body`인 `CAD_PATTERN` `feature`), 방향이나 축(있고 앞 피처의 면 위에 놓인
  작업면, 또는 앞 피처의 면)과 간격이나 각도, 또는 대칭면, 그다음 `count`, 마지막으로 적용 수 누계
  (`CAD_PATTERN` `limit`)를 검사합니다. `features`에는 어떤 명령 ID든 쓸 수 있고, `extrude`, `revolve`,
  `hole`이 아니면 `cause` `kind`입니다.
- **편집(A 갈래).** `workspace-cad-features.mjs`의 `addFeature`와 `editFeature`는 세 명령을 받아
  `next_id`에서 ID(접두어 `shell`, `pattern`, `draft`)를 주고, 명령과 방향·축의 키를 3·4절 순서로 씁니다.
  `CAD_FEATURE_PARAMETERS`는 `body`와 `kind`를 뺀 모든 필드이고, 다른 종류의 필드는 읽기가 거부합니다.
  `featureDependents`는 피처를 반복하는 패턴과, 셸이 여는 면·구배가 기울이는 면·방향이 가리키는 면을
  셉니다. 작업면 ID를 주면 그 작업면을 쓰는 스케치, 패턴, 구배를 돌려주고, `deleteWorkplane`은 그런
  작업면을 `/workplanes/<i>`에서 `CAD_FEATURE_IN_USE`로 거부합니다. 단위를 바꾸면 `thickness`와
  `spacing`이 바뀝니다.
- **변경 기록(A 갈래).** `changeRecord`는 문서 규칙의 항목마다, 항목의 참조가 속한 피처의 사본과 안쪽
  벽(5절)마다 같은 항목을 둡니다. 사본을 먼저, 그다음 같은 바디에서 그 피처나 패턴 뒤에 오는 셸의 안쪽
  벽입니다. 문서만으로도, 줄인 `count`나 `features`에서 뺀 피처나 지운 패턴이 없앤 사본의 면, 지운 셸의
  안쪽 벽, `open`에 더한 면과 그 안쪽 벽을 끝냅니다. 출처 규칙에서 사본과 안쪽 벽의 출처는 그것이
  반복하는 피처의 것입니다.
- **면 이름(A 갈래).** `cadFaceLabel(ref, word, doc)`는 참조의 둘째 부분이 가리키는 명령의 op를 읽습니다.
  ID 접두어는 문서에 없는 명령에만 씁니다. 사본은 원본의 이름에 "사본 k"("copy k")를, 안쪽 벽은 바깥 면의
  이름 앞에 "안쪽 벽"("Inner wall")을 붙입니다.
- **작업기(A 갈래 몫).** B 갈래의 단계가 들어가기 전까지 재생은 읽기가 받은 셸, 패턴, 구배를 그 명령에서
  `CAD_REPLAY`로 거부합니다. `cad_replay.DOCUMENT_VERSION`은 8입니다. 버전 1–5 열 실행의 메모리 올림
  (`cad_heat.py`의 `upgrade_v6`)은 버전 6 문서를 한 단계씩 현재 버전으로 올리고, 버전 8 문서는 버전 6·7처럼
  자기 물리를 담습니다.
- **원뿔 격자(C 갈래, 7절).** 원뿔 면의 모든 줄은 가장 넓은 줄의 한 바퀴 점 수를 씁니다. 그래서 각 줄이 이웃
  줄과 한 바퀴 내내 반 걸음 떨어져 있습니다. 줄마다 제 점 수를 쓰면 어딘가에서 위상이 겹쳐, 두 줄의 점 둘씩이
  같은 두 각도에 놓입니다. 이 네 점은 한 평면과 한 원 위에 있는 등변사다리꼴이라 flip으로 없앨 수 없고, 그 사이에
  납작한 사면체가 남습니다. 면은 전개 평면에서 삼각분할합니다: 꼭짓점에서 거리 s, 축 둘레 각 θ인 점은 극반지름
  s, 각 (θ − θ0) sin α에 놓입니다. 원뿔 면의 원 모서리는 같은 점 수로 표본화하며, 걸음에 그 반지름 / 가장 넓은
  반지름을 곱합니다. 직선 모서리는 걸음을 그대로 둡니다. 곡선 허용오차는 면의 가장 작은 곡률 반지름(축에서의
  가장 작은 거리 / cos α)으로 걸음을 줄입니다. 경계가 꼭짓점에 닿는 면은 버전 6 표본을 유지합니다. 원통 면은 버전
  7과 똑같이 표본화합니다(PLC 바이트가 같음). 반지름 5 → 3, 높이 6 mm 원뿔대에서 크기 2, 1, 0.5 mm일 때 원뿔의
  삼각형 수는 면적 / (0.433 걸음²)의 1.39–1.53배입니다(버전 6 표본: 1.6–3.2배).
- **추정의 얇은 벽(C 갈래, 7절).** 메시 전 추정은 바디마다, 두께 t가 크기 / 1.26보다 얇은 벽에서 1 / (1.26
  t)³ − 1 / 크기³을 적분해 6.3배 한 값을 더합니다. 평면 벽으로 된 열린 컵을 크기 1·2 mm로 재 보니, 두께 t인
  벽에서 meshloom의 셀은 약 1.26 t였습니다. 경계를 크기 / 2 간격으로 표본화하고, 표본의 두께는 안쪽 법선 방향으로
  크기 / 1.26 안에서 그 표본을 마주 보며 앞에 놓인 가장 가까운 표본까지의 거리로 잽니다. 마주 본다는 것은 법선이
  반대 방향에서 약 26도 안이라는 뜻입니다. 그래서 45도로 만나는 원뿔과 평면처럼 쐐기의 두 면은 벽이 아닙니다.
  크기의 0.05보다 얇은 두께는 크기의 0.05로 읽습니다. 두 갈래 사이의 공기 틈은 벽이 아닙니다. 컵에서 0.5 mm
  이하일 때 실제 메시 수는 추정의 1.00–1.08배입니다. 크기 2에서 0.1 mm 컵은 곧바로 `CAD_MESH_LIMIT`로
  거부되고, 이전에는 메셔가 34초를 돈 뒤 점 상한에 걸렸습니다. 추정은 메시 작업기가 시작되기 전에 Studio 서버에서
  모든 메시·열해석 요청마다 돌므로, CAD 작업기 시간 한도에도 메시 작업기 시간 한도에도 들어가지 않습니다. 걸리는
  시간은 컵에서 0.01–0.14 s, 사례 N1의 고리에서 크기 1–0.25 mm일 때 0.02–0.23 s, 구멍 64개 판에서 크기 1일 때
  0.57 s입니다.
