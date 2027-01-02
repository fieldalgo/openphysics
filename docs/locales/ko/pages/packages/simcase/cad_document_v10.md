# CAD 문서 버전 10: 과도 열, 전기 전도, 줄 발열

[English](../../../../../packages/simcase/cad_document_v10.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 9](cad_document_v9.md) · [버전 6](cad_document_v6.md) · [버전 11](cad_document_v11.md)

**상태: 계약, 구현됨.** 이 문서는 Studio CAD 6단계의 첫 부분(6a), 곧 버전 9가 만들 수 있는 모든 모델의
과도 열, 정상 전기 전도, 줄 발열의 계약입니다. 재료, 면 선택, 메시는 4단계 열 경로의 것을 그대로 씁니다.
Studio와 CAD 작업기는 버전 10을 읽고 검사하며 현재 버전으로 올립니다. [물리 인수 코퍼스](cad_physics_acceptance.md)에
등록한 18건 가운데 16건이 연결되어 돌며, TH1과 TH3은 그 행에 적은 이유로 등록 상태로 남습니다. 나중에 계약을 고칠 수 있습니다. 고치는 변경은 이 문서와 영어 문서, 영향을 받는 시험을 함께 고칩니다.

버전 10은 [버전 9](cad_document_v9.md)를 넓히며, 그것을 거쳐 [버전 6](cad_document_v6.md)의 물리를
넓힙니다. 이 문서가 다시 적지 않은 규칙은 버전 9의 해당 절이 그대로 적용되며, 그것을 거쳐 버전 8부터
4까지도 적용됩니다. 버전 6 9절의 정상 열 경로는 바뀌지 않습니다. 버전 10이 더하는 것:

- 과도 열(`density`, `specific_heat`)과 전기 전도(`electrical_conductivity`)를 위한 재료 속성;
- **스터디**: 문서에 두는 이름 붙은 해석 설정. 과도 열, 정상 전기 전도, 줄 발열(전기 전도가 바디를
  데우는 것, 정상 또는 과도)의 세 종류;
- 고정 전위 조건을 가진 **전기** 조건 범주;
- 세 종류를 simcase 공개 API로 푸는 것, 그 결과 기록, 보존 검사, 크기 한도, 진행 표시와 취소;
- 버전 9에서 올리기와 이 경로들의 거부.

온도에 따라 바뀌는 재료 속성, 시간에 따라 바뀌는 조건, 시간에 따라 켜고 끄는 열원, 바디 사이 접촉
열전달, 복사, 총전류를 정한 전극, 교류, 자기 효과, 온도가 전기전도율을 바꾸는 것(양방향 연성), 구조,
실행 사이 비교는 이 버전에 없습니다(14절이 열린 항목을 나열합니다).

**새 버전인 이유.** 버전 9 읽기는 모든 단계에서 모르는 키를 거부합니다(버전 6 1절). 재료 속성, 조건
종류, `studies` 목록은 새 키와 값이므로, 버전 9를 보정하면 이전 버전 9 읽기가 거부하는 버전 9 파일이
생깁니다. 버전 10 파일은 새 버전이 늘 그렇듯 그 읽기에서 `CAD_VERSION_NEWER`로 거부됩니다.

## 1. 문서

```json
{
  "format": "openphysics-cad",
  "version": 10,
  "name": "Busbar",
  "unit": "mm",
  "next_id": 13,
  "files": [],
  "workplanes": [],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "YZ", "points": [], "lines": [], "arcs": [],
     "circles": [], "constraints": []},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 100, "flip": false}
  ],
  "materials": [
    {"id": "mat4", "name": "Copper", "thermal_conductivity": 390, "density": 8940,
     "specific_heat": 385, "electrical_conductivity": 58000000}
  ],
  "bodies": [{"body": "body3", "material": "mat4"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc5", "kind": "potential", "volts": 0,
     "faces": ["body3/extrude2/sketch1/start"], "unresolved": []},
    {"id": "bc6", "kind": "potential", "volts": 0.01,
     "faces": ["body3/extrude2/sketch1/end"], "unresolved": []},
    {"id": "bc7", "kind": "convection", "coefficient": 15, "ambient_kelvin": 293.15,
     "faces": ["body3/extrude2/sketch1/side/top", "body3/extrude2/sketch1/side/bottom"], "unresolved": []}
  ],
  "studies": [
    {"id": "study8", "name": "Resistance", "kind": "electric"},
    {"id": "study9", "name": "Warm-up", "kind": "joule", "initial_kelvin": 293.15,
     "time": {"end_s": 600, "steps": 120, "save_every": 10}},
    {"id": "study10", "name": "Cool-down", "kind": "transient_heat", "initial_kelvin": 350,
     "time": {"end_s": 600, "steps": 60}}
  ]
}
```

스케치는 줄여 적었습니다(YZ 위 10 × 5 mm 직사각형이고 옆면은 `top`, `bottom`, `left`, `right`). `end` 캡은
10 mV, `start` 캡은 0 V로 묶여 막대에 약 290 A가 흐릅니다(`R = L / (σ A) ≈ 34.5 μΩ`). 윗면과 아랫면은 대류로
열을 잃고 다른 면은 단열입니다. `study8`은 막대의 저항을 주고, `study9`는 막대를 10분 동안 데우며 열 번째 상태마다 남기고,
`study10`은 전기 조건을 무시하고 고른 350 K에서 식힙니다.

키는 보인 순서로 씁니다. `studies`는 필수이고, 비어 있으면 `[]`로 `conditions` 뒤에 씁니다. 읽기는 버전
6처럼 모든 단계에서 모르는 키를 거부합니다. 선택 키는 기본값과 다를 때만 씁니다. 기본값으로 읽은 키는
받아들이고 적힌 그대로 둡니다(버전 6 1절).

## 2. 식별자

버전 9 2절이 적용됩니다. 스터디는 접두어 `study`를 쓰고, ID는 다른 모든 ID처럼 `next_id`에서 받습니다.

## 3. 단위

버전 6 3절이 적용됩니다. 물리값은 문서 단위와 무관하게 고정 SI 단위이며, 단위를 바꿔도 그대로입니다.
새 필드:

| 필드 | 단위 | 범위 |
|---|---|---|
| `density` | kg/m³ | (0, 10⁵] |
| `specific_heat` | J/(kg·K) | (0, 10⁵] |
| `electrical_conductivity` | S/m | (0, 10⁹] |
| `volts`(전위) | V | [−10⁶, 10⁶] |
| `initial_kelvin` | K | [1, 2000] |
| `time.end_s` | s | [10⁻⁶, 10⁹] |
| `time.steps` | 정수 | 1–10000 |
| `time.save_every` | 정수 | 1부터 `steps`까지, 기본값 1, 저장 시각 201개 이하 |

괄호가 달리 말하지 않으면 경계를 포함합니다. 형이 틀린 값은 그 경로에서 `CAD_SCHEMA`, 범위 밖 수는 그
경로에서 `CAD_RANGE`입니다. 정수 필드는 소수부가 없는 JSON 수(`120`이나 `120.0`)를 받고, `120.5`는
`CAD_SCHEMA`입니다.

## 4. 재료

`materials`는 `{"id", "name", "thermal_conductivity", "density", "specific_heat",
"electrical_conductivity"}`를 나열하며, 뒤의 셋은 선택이고 있으면 이 순서로 씁니다. `id`, `name`,
`thermal_conductivity`는 버전 6 규칙 그대로입니다. 속성이 없는 재료도 지정하고 저장할 수 있으며, 그
속성이 필요한 풀이가 그 바디를 거부합니다(9절).

`density`와 `specific_heat`는 재료 표가 주는 대로 따로 둡니다. 과도 풀이는 그 곱인 부피 열용량 ρc를
J/(m³·K)로 씁니다. `electrical_conductivity`는 상수이며, 이 버전에서는 온도에 따라 바뀌지 않습니다.

**도체 바디.** `electric`이나 `joule` 스터디에서 재료에 `electrical_conductivity`가 있는 바디는 **도체
바디**이고, 다른 바디는 전기 절연체입니다. 전류는 도체 바디에만 흐르며, 절연 바디는 `joule` 스터디의 열
풀이에 여느 열 풀이처럼 참여합니다(구리 배선 아래의 회로 기판). 바디 설정(`bodies`)은 버전 6 4절
그대로입니다.

## 5. 스터디

스터디는 이름 붙은 해석 설정입니다. `studies`는 16개 이하를 나열합니다.

| 종류 | `id`, `name`, `kind` 다음 필드 | 푸는 것 |
|---|---|---|
| `transient_heat` | `initial_kelvin`, `time` | 고른 초기 온도에서 시작하는 열용량 있는 열 |
| `electric` | — | 도체 바디의 정상 전기 전도 |
| `joule` | 없음, 또는 `initial_kelvin`과 `time` | 정상 전기 전도 뒤 줄 열을 열원으로 한 열. `time`이 없으면 정상, 있으면 과도 |

- `name`은 재료 이름 규칙을 따릅니다(1–80 코드 포인트, 공백만은 안 됨, 겹쳐도 됨).
- `time`은 `{"end_s", "steps", "save_every"}`입니다. 풀이는 고른 격자 `t_k = k · end_s / steps`,
  k = 0 … `steps`에서 돕니다. 결과는 모든 구간의 값과 **저장 시각**의 장을 남깁니다. 저장 시각은 `t_0`,
  `save_every`번째 걸음마다, `t_end`이며, 그 수는 `1 + ⌊steps / save_every⌋`이고 `save_every`가 `steps`를
  나누지 않으면 하나 더입니다. 저장 시각이 201개를 넘으면 `time/save_every`에서 `CAD_RANGE`입니다. 걸음
  수는 그 밖에는 문서가 아니라 실행의 크기로 제한됩니다(`CAD_RESULT_LIMIT`, 10절).
- `joule` 스터디는 `initial_kelvin`과 `time`을 둘 다 갖거나 둘 다 갖지 않습니다. 하나만 있으면 그
  스터디에서 `CAD_SCHEMA`입니다. 다른 종류의 필드(`electric` 스터디의 `time`)는 그 필드에서
  `CAD_SCHEMA`입니다.
- `initial_kelvin`은 모델 전체에 하나인 온도입니다. 바디별 온도는 이 버전에 없습니다(14절).
- 버전 6의 정상 열은 스터디가 아닙니다. 스터디를 가리키지 않는 실행은 버전 6 열 경로 그대로입니다(9절).

스터디는 조건 다음에 문서 순서로 검사하고, 첫 실패를 알립니다. 스터디는 문서의 다른 것을 가리키지
않으므로, 모델을 고쳐도 스터디가 무효가 되지 않습니다.

**문서에 두는 이유.** 실행 기록은 문서를 품습니다(버전 6 9절). 스터디가 문서에 있으면 모든 실행을 기록만으로
다시 할 수 있고, 실행 취소, 저장, 6c단계의 비교가 해석 설정을 모델처럼 다룹니다. 메시 설정(`h_mm`,
`curve_tolerance_mm`)은 버전 6처럼 실행 요청에 남습니다.

## 6. 조건

조건은 버전 6 6절처럼 `{"id", "kind", <값 필드>, "faces", "unresolved"}`입니다. 버전 10은 **전기**
범주를 더합니다.

| 종류 | 범주 | 값 필드 | 뜻 |
|---|---|---|---|
| `fixed_temperature`, `convection`, `heat_flux` | 열 | 버전 6과 같음 | 그대로 |
| `mesh_size` | 메시 | `size` | 그대로 |
| `potential` | 전기 | `volts` | 면의 노출된 부분의 전위 |

전기 조건이 없는 면은, 열 조건이 없는 면이 단열인 것처럼 전기적으로 절연입니다. `insulated` 종류는
없고, 접지는 따로 종류를 두지 않고 0 V의 `potential`입니다. 한 면에 열 조건과 전기 조건을 함께 둘 수
있습니다(식히기도 하는 단자). 범주가 다르므로 각 조건은 그것을 읽는 스터디에서 적용됩니다. 열 조건은 모든 스터디에서 시간에 대해 상수입니다. 스터디는 필요한 범주만 읽습니다.
`transient_heat`는 열 조건, `electric`는 전기 조건, `joule`는 둘 다입니다.

- **겹침.** 한 면은 범주마다 조건 하나에만 들어갑니다. 열 하나, 전기 하나, `mesh_size` 하나입니다. 이를
  어긴 문서는 버전 6처럼 `CAD_CONDITION_OVERLAP`로 거부하며, 편집 연산도 같습니다.
- **만나는 전극.** 노출된 부분이 모서리나 점에서 만나는(버전 6 8절의 절점 분리 뒤) 두 전기 조건은 값과
  무관하게 `electric`이나 `joule` 풀이에서 `CAD_CONDITION_CONFLICT`와 `params.faces`로 거부합니다.
  문서 순서로 첫 쌍을 알립니다. 전기 풀이기는 서로 떨어진 전극을 받고, 각 조건이 자기 전류를 알리기
  때문입니다. 한 조건의 면끼리는 만나도 되며 하나의 전극이 됩니다. 메시 경로는 이를 검사하지 않습니다.
- **면 따라가기, 막기, 가려진 면.** 모든 종류에 버전 6 6절과 같습니다. `changeRecord → applyChangeRecord`가
  전기 조건을 면과 함께 옮기고, `unresolved` 항목은 메시와 풀이를 막으며(`CAD_UNRESOLVED`), 노출된 부분이
  없는 면의 전기 조건은 `electric`이나 `joule` 풀이에서 `CAD_CONDITION_INTERFACE`로 거부합니다.

## 7. 편집 연산과 실행 취소

버전 9와 버전 6 7절이 적용됩니다. 버전 10은 다음 연산을 더하며, 각각 이력 한 항목입니다.

- 재료의 `density`, `specific_heat`, `electrical_conductivity`를 정하거나 지웁니다;
- 면 선택에 전기 조건을 적용, 교체, 제거합니다. 교체와 제거는 전기 범주를 가리키며, 그 면의 열 조건과
  `mesh_size` 조건은 그대로입니다;
- 스터디를 더하고(`next_id`의 ID), 이름을 바꾸고, 종류나 필드를 바꾸고, 지웁니다. 종류를 바꾸면 `id`와
  `name`은 남고 새 종류가 받지 않는 필드는 빠집니다. Studio는 빠진 값을 문서가 아니라 그 세션의 패널에
  둡니다;
- 단위 변경은 스터디와 전기 조건에 아무것도 하지 않습니다(SI 값).

바디 항목이 가리키는 재료를 지우는 것은 여전히 거부합니다(`CAD_FEATURE_IN_USE`). 스터디를 가리키는 다른
항목은 없으므로 스터디 삭제는 거부되지 않으며, 그 저장된 실행은 이력이 됩니다(10절).

## 8. 메시

버전 9 7절과 버전 6 8절이 그대로 적용됩니다. 모든 스터디는 정상 열 경로처럼 모델을 메시하며 메시 키도
같습니다. 메시는 형상, `mesh_size` 조건, 실행의 `h_mm`과 `curve_tolerance_mm`에 따르고 스터디나 조건
값에는 따르지 않으므로, 보관한 메시 하나가 모델의 모든 스터디에 쓰입니다.

## 9. 풀이

**입력.** 실행 요청은 스터디를 ID(`study`)로 가리킵니다. 가리키지 않은 요청은 버전 6 정상 열 실행 그대로이고,
`studies`에 없는 ID를 가리킨 요청은 `/study`에서 `CAD_ID_UNKNOWN`입니다. 풀이는 스터디, 재료, 바디 설정,
조건, 경계면 상태를 문서에서, `h_mm`과 `curve_tolerance_mm`을 요청에서 받습니다. 버전 1–9 문서에는
스터디가 없으므로 정상 열 경로만 돕니다.

**거부 순서.** 3–6절의 문서 검사 뒤에 스터디 실행은 다음을 검사하며, 각각 문서 순서로 첫 항목을
알립니다.

1. `CAD_UNRESOLVED`, `CAD_MESH_UNSUPPORTED`, `CAD_CONDITION_INTERFACE`(`transient_heat`와 `joule`는
   열 조건, `electric`와 `joule`는 전기 조건), 버전 6과 같음;
2. `CAD_CONDITION_CONFLICT`: 열은 만나는 고정 온도(버전 6), 전기는 만나는 전극(6절);
3. `CAD_MATERIAL_MISSING`(버전 6): `transient_heat`나 `joule` 스터디에서 재료가 없는 바디. `electric`
   스터디에서는 그런 바디가 절연체이고 거부되지 않습니다;
4. `params` `{"body", "material", "property"}`의 `CAD_MATERIAL_PROPERTY`: `transient_heat`와 과도
   `joule`에서 재료에 `density`, 그다음 `specific_heat`가 없는 바디;
5. `electric`와 `joule`는 `params.reason`이 있는 `CAD_ELECTRIC`: 도체 바디가 없으면 `no_conductor`;
   도체가 아닌 바디의 면에 있는 전기 조건은 `params.face`와 함께 `insulator`; `potential` 조건의 노출된
   면이 없는 전기 묶음(붙은 접촉 면적으로 이어진 도체 바디)은 `params.bodies`와 함께 `anchor`;
6. `CAD_HEAT_ANCHOR`(버전 6 9절)는 정상 `joule` 스터디에만 적용합니다. 과도 풀이는 열용량이 온도 수준을
   정하므로 고정점이 필요 없습니다;
7. `CAD_MESH_LIMIT`, 그다음 메시와 `CAD_MESH_QUALITY`, 버전 6과 같음;
8. 풀기 전에 메시 절점 수로 `CAD_RESULT_LIMIT`(10절);
9. 풀이와 그 검사: `reason` `balance`의 `CAD_ELECTRIC`나 `CAD_HEAT`. 과도 풀이에서는 `params.interval`이
   처음 실패한 구간을 가리킵니다.

6단계까지의 검사는 문서와 PLC만 있으면 되므로, 거부될 실행에는 메시를 만들지 않습니다.

**전기 방정식.** 도체 바디에서 각 바디의 상수 σ로 `−div(σ grad V) = 0`입니다. `potential` 조건은 면의
노출된 부분에서 V를 정합니다. 다른 모든 면, 떨어진
쌍의 가려진 부분, 도체와 절연 바디 사이 접촉 면적은 절연입니다. 도체 바디 사이의 붙은 접촉은 전류를
통하고 V를 연속으로 둡니다. 사면체는 선형(P1)이므로 전류 밀도 `J = −σ grad V`와 줄 열 밀도
`q_J = σ |grad V|²`는 사면체마다 일정합니다.

**열 방정식.** 모든 바디에서 `ρc ∂T/∂t − div(k grad T) = q + q_J`(과도) 또는
`−div(k grad T) = q + q_J`(정상 `joule`)입니다. q는 바디의 `heat_source_density`, q_J는 줄 열(도체
바디 밖과 `transient_heat`에서는 0)입니다. 도체 바디는 둘 다 가질 수 있으며, 그 `heat_source_density`는
줄 열에 더해집니다. 열 조건과 경계면은 버전 6 9절의 것입니다. 시간 걸음은 5절의
격자 위 후방 오일러이고, 일관된 P1 열용량을 씁니다.

**초기 온도.** 모든 절점은 `initial_kelvin`에서 시작합니다. 단 `fixed_temperature` 조건이 있는 면의
절점은 `t_0`부터 그 조건의 값을 갖습니다. 다른 온도로 고정한 면은 `t_0`의 계단 변화입니다(갑자기 데운
벽이라는 고전 문제). 문서 수준 엔진 `thermal.transient3d`는 초기 온도와 다른 고정 온도를 거부하지만, 사용자가
바로 그 경우를 모델링하므로 CAD 경로는 계단을 허용합니다(D1).

**엔진 연결.** Studio는 simcase 공개 API(`simcase.__all__`)로만 엔진에 닿습니다
(`tests/simcase/test_studio.py::test_studio_uses_only_the_public_api`와
`tests/simcase/test_studio_thermal_acceptance.py::test_studio_thermal_uses_exported_physics_api_only`).
문서 수준 함수 `solve_transient_thermal3d`와 `solve_joule3d`는 형식 0.3 문서를 받고 다른 경로의 메시를
거부하므로 CAD 경로는 쓰지 않습니다. 풀이 부분이 `solve_steady_heat3d`, `mesh3d_from_mesher`,
`heat_rates_by_name` 곁에 얇고 문서화된 감싸기를 simcase 공개 API에 더합니다. 기존 셋은 그대로입니다.

- `solve_transient_heat3d(mesh, time, initial_temperature, prescribed_temperature,
  thermal_conductivity, volumetric_heat_capacity, heat_source_density=None, inward_heat_flux=None,
  convection=None)`: galerkin의 `transient_heat3d.solve_transient_heat_3d` 뒤에 `thermal.transient3d`의
  구간 균형 검사(`transient_checks.check_transient_result`: 각 구간의 수준 오차가 가장 큰 절대 온도의
  10⁻⁶배 이하)를 합니다. `(solution, solver_version, level_error)`를 돌려주며, 마지막 값은 K 단위의 가장 큰
  구간 수준 오차(기록의 `level_error_k`)입니다. 검사에 실패하면 `balance_error`가 있는
  `ValueError`를 냅니다;
- `solve_electric3d(mesh, prescribed_electric_potential, electrical_conductivity)`: galerkin의
  `electric3d.solve_steady_electric_3d`이며, 자유 잔차와 전력 균형을 10⁻¹⁰에서 검사합니다.
  `(solution, solver_version)`을 돌려줍니다.

`joule` 풀이는 도체 바디의 사면체에서 `solve_electric3d`, 그다음 전체 메시에서 사면체마다 `q + q_J`로
`solve_steady_heat3d`나 `solve_transient_heat3d`입니다(두 galerkin 풀이기 모두 사면체마다 열원 값 하나를
받습니다). σ가 상수이면 전기장이 온도나 시간에 따라 바뀌지 않으므로 전기 풀이 한 번이 모든 구간에
쓰입니다. galerkin의 연성 풀이 `transient_joule_heat3d.solve_transient_joule_heat_3d`는 온도에 따른 σ를
위한 것이며 이 버전에서는 쓰지 않습니다. 위 이름은 계약의 것이며, 검토가 요청하면 풀이 부분이 착지 전에 API
참고 문서에서 바꾸고 최종 이름을 15절에 적습니다.

**열량과 전류.** (7a단계에서 고침, 버전 13 10절과 14절.) 면, 조건, 경계면, 바디별 열량은 거기서 고친 버전 6 9절을
따르며, 과도 풀이에서는 각 구간 끝에서 구합니다(galerkin이 거기서 표본을 뜨는 값, 잔차에 용량 항 포함).
전류도 모든 도체 바디에 걸쳐 조립한 전기 잔차 `K V`로 같은 규칙을 따릅니다. 붙잡힌 절점의 잔차는 그곳에 닿는
붙잡힌 면에 가며(한 바디면 잔차 전부, 여러 바디의 전극 면이 만나면 바디마다 제 요소 잔차), 전극 면의
`outward_a`는 그 바디 몫의 일관 유속을 적분하고, `potential` 조건의 전류는 그 면들의 합이며(전극은 서로 떨어져
있으므로 두 조건이 한 절점을 나누지 않음), 다른 면은 0을 주고, 접합 접촉에서 a에서 b로 가는 전류는 절점마다
a의 붙잡힌 면 몫에서 a의 요소 잔차를 뺀 값이며, 바디 셋 이상이 만나는 변에서는 [버전 17의 14절](cad_document_v17.md#14-바디-셋-이상이-한-변에서-만날-때-오가는-양)을 따릅니다. 도체 바디마다 균형이 정확히 맞고, `power_w = Σ a·v`는 줄 열과 같으며, `balance_a`는 0입니다. 모두
풀이기 정밀도 안입니다. 줄 열 밀도 `q_J`, 바디마다의 `joule_w`, `generated_w`, 전위와 온도는 장에서 나오므로
바뀌지 않습니다. 고치기 전에는 모서리에서 접합 접촉과 만나는 전극이 전류의 일부를 접촉에 주었습니다. 닫힌
형식이 500 A인 접합된 두 판에서 조건 전류가 h = 2 mm에서 3.95 %, h = 1 mm에서 2.0 % 어긋났고 h 차수로
수렴했습니다.

## 10. 결과

**기록.** 스터디 실행은 기록 하나 `{"result", "run", "document", "study", "settings", "mesh_key",
"mesh", "versions", "values", "maps", "field", "surface"}`를 이 순서로 저장합니다. `cad-steady-heat-v3`와
같은 꼴이고, `study`는 스터디 ID, `result`는 다음과 같습니다.

| 스터디 | `result` |
|---|---|
| `transient_heat` | `cad-transient-heat-v1` |
| `electric` | `cad-electric-v1` |
| `joule` | `cad-joule-v1` |

`settings`, `mesh_key`, `mesh`, `maps`는 `-v3`와 같습니다. `versions`는 메시 키의 버전, `galerkin`,
`analysis_adapter: 1`을 담습니다.

**열 값**(`transient_heat`, `joule`의 `heat` 부분). 정상 `joule` 스터디는 `-v3` 기록의 `values`와 정확히
같습니다. 과도 풀이는 다음과 같습니다.

- `times_s`: 격자, `steps + 1`개의 수;
- `outward_w`, `conditions_w`, `interfaces.<tag>.w`: `-v3`와 같되 각각 `steps`개 수의 목록이며, 각 구간의
  열량(구간 끝 표본);
- `bodies.<body>`: `generated_w`(시간에 대해 일정한 수 하나), `volume_mm3`, 그리고 격자 위의 목록
  `stored_j`(`ρc ∫ T dV`, 0 K에서 0), `minimum_k`, `maximum_k`;
- `balance_w`: `steps`개 수의 목록. 구간마다 저장 열의 변화율에 `outward_w`의 합을 더하고 `generated_w`의
  합을 뺀 값이며, 풀이기 정밀도 안에서 0;
- `level_error_k`: 균형 검사(9절)의 가장 큰 구간 수준 오차.

**전기 값**(`electric`, `joule`의 `electric` 부분):

- `outward_a`: 노출된 부분이 있는 도체 바디의 면 참조마다, 그 부분을 통해 고체를 떠나는 전류(절연 면은 0);
- `conditions`: 전기 조건 ID마다 `{"a", "v"}`. 그 면을 통해 고체로 들어가는 전류와 전위;
- `interfaces`: 도체 바디 사이 접촉 태그마다 `{"a", "area_mm2", "state"}`, a에서 b로 가는 전류(떨어졌으면 0);
- `bodies`: 도체 바디마다 `joule_w`, `volume_mm3`, `minimum_v`, `maximum_v`;
- `balance_a`: `outward_a`의 합(풀이기 정밀도 안에서 0), 그리고 `power_w`: 고체로 들어가는 전력
  `Σ conditions.a × conditions.v`이며, 풀이기의 10⁻¹⁰ 안에서 `joule_w`의 합과 같음.

`joule` 기록의 `values`는 이 두 부분으로 된 `{"electric", "heat"}`이며, 거기서 바디의 `generated_w`는
그 `joule_w`를 포함합니다.

**장.** `field`는 `-v3`처럼 메시를 담고, 다음을 더합니다.

- `temperature_k`: 정상 풀이는 절점 배열 하나, 과도 풀이는 저장 시각마다 배열 하나이며 `saved_s`가 그
  시각들을 나열(`t_0`, `save_every`번째 걸음마다, `t_end`). `t_0`의 배열은 고정 온도 면의 절점에서는 그
  고정 값을, 다른 모든 절점에서는 `initial_kelvin`을 담음(9절);
- `potential_v`(절점)와 `current_density_a_m2`(사면체마다 수 셋): 전체 메시 크기이고, 값은
  `conducting_regions`가 나열하는 영역인 도체 바디 사면체의 것. 절연 바디의 사면체에만 속한 절점의
  전위는 NaN(도체와의 접촉 면적 위 절점은 도체의 전위), 절연 사면체의 전류 밀도는 0.

`field.boundary_faces`는 모든 기록 종류에서 `-v3`처럼 참조가 있는 노출 면을 모두 담습니다. 전기 기록도
절연 바디의 면을 나열합니다.

`surface`는 `-v3`처럼 노출된 면을 담고, 저장 시각마다 온도를, `electric`와 `joule`에서는 전위를 담습니다.
장과 표면 배열의 값은 `-v3`처럼 묶어 씁니다.

**크기 한도.** 풀기 전에, N을 메시 절점 수로 하여 과도 실행을 `params` `{"reason", "values", "limit"}`의
`CAD_RESULT_LIMIT`로 거부합니다.

- `(steps + 1) × N > 2 × 10⁷`이면 `reason` `solve`(풀이기가 담는 온도 이력, `thermal.transient3d`의 값 수
  한도. CAD 경로에는 시각 수 한도가 따로 없음);
- saved를 저장 시각 수로 하여 `saved × N > 5 × 10⁶`이면 `reason` `record`(기록의 온도장, 약 40 MB).
  Studio는 더 큰 `save_every`를 제안합니다.

**작업으로 도는 실행.** 스터디 실행은 CAD 밖의 3D 실행(`heat3d_runs.py`)처럼 작업입니다.

- `POST /api/model3d/cad/runs`에 `{doc, study, h_mm, curve_tolerance_mm}`(`study`는 선택, `doc`은 다른 CAD
  경로와 같음)을 보내면
  9절의 6단계까지 검사한 뒤 실행을 시작하거나 그 거부로 답하며, `{run}`을 돌려줍니다. `study`가 없으면
  정상 열 실행이며, 전처럼 `-v3` 기록을 저장합니다;
- `GET /api/model3d/cad/runs/<run>`은 도는 동안 `{status, phase, interval, intervals, elapsed_s,
  estimate_s}`를, 끝나면 `{status: "done", record}`나 `{status: "refused", <거부>}`를 돌려줍니다;
- `POST /api/model3d/cad/runs/<run>/cancel`은 실행을 끝냅니다.

`status`는 `running`, `done`, `refused`, `cancelled`입니다. `phase`는 `mesh`, `electric`, `heat`입니다.
`interval`은 과도 열 단계에서 `intervals`(= `steps`) 중 마지막으로 끝난 구간이고, 그 밖에는 0입니다.
`estimate_s`는 남은 시간입니다. `mesh`에서는 `null`(버전 9 7절의 메시 추정은 초가 아니라 요소 수를 셈),
과도 열 단계에서는 구간 하나가 끝난
뒤 그 단계의 `elapsed_s` × `(intervals − interval) / interval`이며, 모르면 `null`입니다. Studio는 저장된
장을 기록에서 꺼내 어느 저장 시각에서나 보입니다.

`POST /api/model3d/cad/heat`은 호환을 위해 그대로 둡니다. 버전 6의 동기 정상 열 경로입니다. 취소하면 풀이
자식 프로세스를 바로 끝내고, 계산 자리를 놓고, 기록을 저장하지 않으며, `CAD_RUN_CANCELLED`로 답합니다.
Studio는 이를 오류가 아니라 알림으로 보입니다. 서버의 스터디 실행 시간 한도(기본 900 s, 동기 경로는 180 s
그대로)를 넘긴 실행은 같은 방식으로 `CAD_RUN_TIMEOUT`으로 끝납니다. 계산 자리 하나를 지금처럼 메시와 정상
경로가 함께 씁니다(`CAD_HEAT_BUSY`). 기록은 `-v3` 기록처럼 모델과 함께 보관하며, 이 버전은 그것을 담는
파일이나 세션 형식을 바꾸지 않습니다.

**읽기**는 이 종류의 기록에 이 절이 나열하지 않은 필드가 최상위, `settings`, `values`와 그 부분, 각 항목에
있으면 거부합니다. `versions`는 메시 키의 버전, `galerkin`, `analysis_adapter`만 정확히 담습니다.

**이력.** 기록은 그 스터디가 같은 필드로 아직 있고, `settings`가 보이는 실행 설정과 같고, `document`가 그
스터디가 읽지 않는 것을 뺀 현재 문서와 같을 때 **현재**입니다. 빼는 것은 모델 `name`, 모든 재료와 스터디의
`name`, `next_id`(스터디나 조건을 더하면 커짐), 다른 모든 스터디, 스터디가 읽지 않는 범주의 조건, 쓰지 않는
재료 속성(정상 풀이의 `density`와 `specific_heat`, `transient_heat`의 `electrical_conductivity`)입니다.
이전 버전 문서를 담은 기록은 먼저 현재 버전으로 읽습니다. 줄 스터디를 고쳐도 과도 열 결과는
이력이 되지 않습니다. 버전 10 문서의 `-v3` 기록도 같은 방법으로 비교하므로, 스터디, 전기 조건, 새 속성
셋은 그것을 이력으로 만들지 않습니다. 메시 키는 비교하지 않습니다. 버전 6처럼 새 작업기, 메셔, 풀이기
버전만으로는 기록이 이력이 되지 않습니다. 그 밖의 경우 기록은 버전 6 9절처럼 이력입니다.

## 11. 거부 코드

버전 9의 코드가 적용됩니다. 새 코드와 바뀐 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_MATERIAL_PROPERTY` | 풀이에 필요한 속성이 바디의 재료에 없음. `params` `{body, material, property}` |
| `CAD_ELECTRIC` | 돌 수 없거나 전기 풀이가 실패한 전기·줄 스터디. `params.reason`: `no_conductor`(도체 바디 없음), `face`와 함께 `insulator`(도체가 아닌 바디의 전기 조건), `bodies`와 함께 `anchor`(`potential` 전극이 없는 전기 묶음), `error_rel`과 함께 `balance`(실패한 잔차나 전력 비율, 10⁻¹⁰ 초과 시 거부) |
| `CAD_HEAT` | 과도 풀이에도 씀. `reason` `balance`의 `error_rel`은 가장 큰 구간 수준 오차를 가장 큰 절대 온도로 나눈 값(10⁻⁶ 초과 시 거부)이고, `interval`은 처음 실패한 구간 |
| `CAD_RESULT_LIMIT` | 이력이나 기록이 너무 커질 과도 실행. `params` `{reason, values, limit}` |
| `CAD_RANGE` | 저장 시각이 201개를 넘는 시간 격자에도 씀. `/studies/<i>/time/save_every`에서 |
| `CAD_RUN_CANCELLED` | 사용자가 실행을 취소함. 기록 없음 |
| `CAD_RUN_TIMEOUT` | 실행이 서버의 스터디 실행 시간 한도를 넘김. 기록 없음 |
| `CAD_CONDITION_CONFLICT` | 노출된 부분이 만나는 두 전기 조건에도 씀(값과 무관) |
| `CAD_CONDITION_OVERLAP` | 한 면의 두 전기 조건에도 씀 |
| `CAD_CONDITION_INTERFACE` | 노출된 부분이 없는 면의 전기 조건에도 씀 |
| `CAD_ID_UNKNOWN` | 없는 스터디를 가리킨 실행 요청에도 씀(`/study`) |

코드를 더하는 변경은 두 언어의 이 표에 더합니다.

## 12. 호환성

- **읽기.** 읽기는 버전 1–10을 받습니다. 버전 9 파일은 먼저 버전 9 문법으로 검사하고(버전 10이 더한 키나
  종류는 `CAD_SCHEMA`), 올린 뒤 버전 10으로 검사합니다. 올리기는 `version`을 10으로 하고 `conditions`
  뒤에 `"studies": []`를 붙이며, 다른 것은 바뀌지 않습니다. 버전 1–8은 먼저 버전 9 9절대로 버전 9가
  됩니다.
- **저장**은 버전 10을 씁니다. 올린 파일은 전처럼 재생하고 메시하고 정상 열을 풉니다.
- **이전 Studio**는 버전 9까지 읽고 버전 10을 `CAD_VERSION_NEWER`로 거부합니다.
- **저장된 결과.** `cad-steady-heat-v3` 기록은 뜻이 그대로이며, 그 읽기는 버전 6부터 10까지의 문서를
  품은 것을 받습니다. 이전 버전 기록을 다시 계산하면 그 문서를 메모리에서 올립니다.
- **작업기.** 작업기는 스키마 부분의 문서 읽기로 버전 10을 읽습니다. 작업기 프로토콜 8과 PLC는 그대로입니다.

## 13. 누가 무엇을 바꾸는가

| 부분 | 맡는 것 | 내놓는 것 |
|---|---|---|
| 스키마와 편집 | `workspace-cad-schema.mjs`, `workspace-cad-physics.mjs`, `workspace-cad-features.mjs`, `workspace-cad-document.mjs`, `workspace-cad-heat-record.mjs`와 새 기록의 읽기, `tools/studio_cad/document.rs`, `cad_replay.DOCUMENT_VERSION` | Studio와 작업기가 똑같이 하는 버전 10 읽기, 검사, 저장; 버전 9에서 올리기; 3–7절: 재료 속성, 스터디, 전기 범주와 그 겹침·개수 규칙, 편집 연산; 10절의 기록 읽기와 이력 비교 |
| 작업기 | `document.rs` 밖의 `tools/studio_cad/` | 바꿀 것 없음으로 봄: 프로토콜 8과 PLC는 전기 조건의 면을 열 조건의 면처럼 나릅니다. 작업기 부분은 이것과 작업기의 올리기 경로를 검토합니다 |
| 풀이 | `cad_heat.py`, 세 종류를 위한 새 `cad_study.py`(또는 이 부분이 정하는 이름), 필요한 곳의 `cad_mesh.py`, 9절의 simcase 공개 감싸기와 그 API 참고 문서 | 9절의 거부 순서; 도체 부분 메시; 과도, 전기, 줄 풀이와 그 양; 10절의 기록, 크기 한도, 작업, 진행, 취소, 시간 한도; 버전 10까지의 `cad_heat.upgrade_v6` 사슬(`DOCUMENT_VERSION`을 올리는 쪽인 스키마 부분이 함께 실음) |
| Studio | `workspace-cad-panel.mjs`, `workspace-cad-materials.mjs`, `workspace-cad-heat.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, `workspace-cad-mesh.mjs`, `workspace-model3d-view.mjs`의 CAD 연결, 스터디를 위한 새 패널 | 재료 속성; 면의 전기 조건; 스터디 목록과 편집기; 스터디 실행 시작, 따라가기, 취소; 결과: 면·조건·바디별 시계열, 저장된 장 위의 시간 막대, 전위와 전류 밀도 지도, 저항(전극 둘인 스터디의 `V / I`)을 유도 문구로; 현재와 이전 결과; 새 거부와 알림을 영어와 한국어로 |
| 인수 | 다른 부분과 따로 하는 6a단계 코퍼스와 그 실행기 | 독립 값을 가진 사례: 표면 온도 계단 뒤의 평판(급수 해), 이른 시각의 반무한 벽(erfc), 집중 열용량, 막대의 저항 `L / (σ A)`와 줄 열 `I² R`, 직렬 두 바디, 양 끝을 고정한 막대의 정상 줄 온도(포물선), 11절의 거부, 버전 9 파일 올리기, 메시와 시간 걸음 수렴 |

일의 순서: 스키마 부분의 읽기와 연산(5c단계처럼 타입 먼저 커밋), 그다음 풀이 부분과 Studio가 스키마 브랜치 위에서 나란히, 인수 부분은
풀이가 착지하기 전에 사례를 등록합니다.

## 14. 결정과 열린 항목

초안 검토가 다음 질문을 정했습니다(결정 먼저, 그다음 이유).

- **D1 `t_0`의 계단: 둡니다.** 고정 온도가 초기 온도와 달라도 됩니다(9절). 문서 수준 엔진의 거부는 그
  엔진의 규칙이고, CAD 경로는 자기 감싸기로 풀이기를 부르며, 갑자기 데운 벽은 사용자가 모델링하고 코퍼스가
  검사하는 사례입니다.
- **D2 만나는 전극: 거부합니다.** 전위가 같아도 거부해(6절) 각 조건이 자기 전류를 알립니다. 같은 전위
  전극의 병합은 이 버전에 없습니다.
- **D3 온도에 따른 σ: 이 버전에 없습니다.** 줄 풀이는 전기 풀이 한 번과 사면체별 열원을 가진 열 풀이로
  남습니다(9절). galerkin의 `ConductivityModel`과 연성 과도 풀이기는 열린 항목입니다.
- **D4 절연 바디: 4절대로.** `electrical_conductivity`가 없는 바디는 전기·줄 스터디에서 절연체이며, 도체
  부분 메시는 풀이 부분의 감싸기 안에서 만듭니다.
- **D5 고른 시간 걸음만.** 등록된 사례는 모두 고른 걸음을 씁니다.
- **D6 한도: 10절대로**(담는 값 `2 × 10⁷`, 저장 값 `5 × 10⁶`, 900 s). 서버가 결과를 메모리에 어떻게
  두는지는 구현 세부이며 이 계약에 들지 않습니다.
- **D7 `volumetric_heat_capacity` 하나가 아니라 `density`와 `specific_heat`**: 재료 표에 더 가깝고, 인수
  코퍼스가 같은 키를 씁니다.
- **D8 스터디 종류마다 기록 종류 하나**(10절). 각 읽기가 엄격하게 남습니다.

열린 항목, 이 버전에 없음:

- **전류 전극.** `current` 조건(총전류가 정해진 등전위 전극, σ가 상수일 때 단위 풀이의 중첩으로 풂)은 첫
  초안에 있었으나 6a단계 검증을 등록된 사례로 줄이려고 뺐습니다. 나중 버전이 버전 10 파일을 바꾸지 않고
  이 종류를 더할 수 있습니다.
- **온도에 따른 전기전도율**(D3), **전극 병합**(D2), **등비나 적응 시간 걸음**(D5).
- **바디별 초기 온도.** 스터디당 `initial_kelvin` 하나로 등록된 사례를 다룹니다. 바디별 값(과도 스터디가
  쓰는 `bodies` 항목)은 버전 10 파일을 바꾸지 않고 나중에 올 수 있습니다.
- **작업으로 도는 정상 열.** 작업 경로는 정상 열도 돌리고, 동기 경로는 호환을 위해 남습니다. Studio는 정상
  실행을 작업 경로로 옮겨도 됩니다. 동기 경로를 없애는 것은 나중 변경에 맡깁니다.

## 15. 구현 노트

부분들이 착지하면서 스키마, 작업기, 풀이, Studio 순서로 더합니다.

- **읽기와 쓰기.** `workspace-cad-schema.mjs`(Studio)와 `tools/studio_cad/document.rs`(작업기)는
  같은 검사와 같은 올리기를 하고, 문서 오류마다 같은 코드, 포인터, `params`를 냅니다
  (`tests/simcase/studio_cad_schema.cjs`는 작업기와도 대조하고, `tests/simcase/test_studio_cad_upgrade.py`).
  버전 9 파일은 먼저 버전 9 문법으로 검사합니다. `studies`는 모르는 키, `potential` 조건은 그 `kind`에서
  `CAD_SCHEMA`, 재료 속성은 모르는 키입니다. 그다음 버전이 10이 되고 `"studies": []`가 붙습니다.
- **검사 순서.** 재료 속성은 재료와 함께 키 순서로 형을 봅니다. 스터디는 조건 다음에 형을 봅니다. 먼저
  종류(`/kind`에서 `CAD_SCHEMA`, 그래서 다른 종류의 키는 모르는 키로 알림), 그다음 키, `id`, `name`, 줄
  스터디의 둘 다 또는 둘 다 아님 규칙(스터디에서), 그다음 `initial_kelvin`과 `time`(키, `end_s`, 그다음
  정수인 `steps`와 `save_every`)입니다. 스터디 ID는 조건 ID 다음에 하나의 이름 공간에 듭니다. 범위는
  피처, 바디 항목, 조건 다음입니다. 재료 속성은 다른 재료 값과 함께, `volts`는 조건 값과 함께, 그다음
  스터디마다 `initial_kelvin`, `end_s`, `steps`, `save_every`를 문서 순서로 봅니다. 소수부가 0인 걸음
  수(`10.0`)는 두 읽기에서 모두 수 10입니다.
- **편집.** `workspace-cad-physics.mjs`는 `setMaterialProperty`(값, 또는 지우려면 null; 재료의
  키는 쓰기 순서), `applyCondition`, `replaceCondition`, `removeConditionFaces`의 `electric` 범주,
  `addStudy`(접두어 `study`), `editStudy`, `renameStudy`, `deleteStudy`를 더합니다. `editStudy`는 새
  종류가 받지 않는 필드를 뺍니다. 연산이 정한 `save_every` 1은 기본값이므로 쓰지 않습니다. 단위를
  바꿔도 스터디, 전위, 재료 속성은 그대로입니다. `workspace-cad-heat-record.mjs`의
  `cadRecordView(doc, study)`는 실행이 읽는 문서 부분을 줍니다(10절). 기록은 그 문서와 현재 문서의 이
  부분이 같을 때 현재입니다.
- **기록 읽기.** `workspace-cad-heat-record.mjs`의 `isCadStudyRecord`는 10절의 기록 셋을 읽습니다
  (`isCadStudyType`이 그 종류를 부름). 필드 말고도 다음을 검사합니다. 스터디가 기록의 문서에 있고 기록의
  종류와 맞는지, 구간 목록은 `steps`개, 격자 목록은 `steps + 1`개이고 `times_s`가 고른 격자 위인지,
  조건이 그 면의 합인지, 구간마다 균형이 맞는지(`balance_w`가 저장 열의 변화율에 밖으로 나가는 열량을
  더하고 발생 열을 뺀 값), 도체 바디마다 밖으로 나가는 전류와 접촉 전류의 합이 0인지(접촉의 `a`는 태그의
  앞 바디에서 뒤 바디로), `power_w`가 `Σ a·v`와 줄 열 모두와 같은지, 바디의 `generated_w`가 열원 곱하기
  부피에 줄 열을 더한 값인지를 모두 그 항의 10⁻⁹ 안에서 봅니다. 맵을 남기면 `saved_s`가 격자의 저장
  시각인지, 장과 표면이 저장 시각마다 온도 배열 하나씩을 담는지도 봅니다. 시험은 풀이가 만든
  기록 셋을 읽습니다(`tests/simcase/cad_study_records.json`).
- **작업기(스키마 부분 몫).** `cad_replay.DOCUMENT_VERSION`은 10이고, `cad_heat.upgrade_v6`은 버전 6 문서를
  거기까지 올리며(버전 10부터 `"studies": []`), `-v3` 기록은 버전 6부터 10까지의 문서를 품습니다.
