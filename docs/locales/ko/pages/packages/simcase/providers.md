# 물리 공급자

[English](../../../../../packages/simcase/providers.md) | **한국어**

[simcase 개요](overview.md)

*공급자*는 simcase의 [물리 레지스트리](../../../../../../packages/simcase/src/simcase/registry.py)에
물리 종류를 더하는 설치된 배포판이다. simcase 자신의 종류는 내장 공급자 `openphysics-fem`이다.
다른 배포판은 simcase를 고치지 않고 종류를 더할 수 있다. 사용자 화면은 데이터만으로 무엇이
설치됐는지 보여 줄 수 있다. 구현은 [`simcase.providers`](../../../../../../packages/simcase/src/simcase/providers.py)에 있다.

**프로토콜 버전 1에는 0.x 동안 깨지지 않는 기록된 표면이 있고, 프로토콜의 나머지는 0.x 동안
불안정하다.** 그 표면은 [프로토콜 1이 고정하는 것](#프로토콜-1이-고정하는-것), 곧 기록
`simcase/provider_protocol_1.json`과 계약 시험이 고정하는 동작이다. 0.x 동안 이 표면을 깨는 변경은
새 프로토콜 버전으로만 오며, simcase는 프로토콜 2를 더한 릴리스 뒤에도 최소 한 minor 릴리스 동안
프로토콜 1을 읽는다. 프로토콜 1 공급자가 모두 계속 동작하는 추가(새 선택 필드, 새로 받아들이는 값)는
어느 릴리스에서든 올 수 있고 기록에 더한다. 표면 밖의 것은 어느 minor 릴리스에서든 바뀔 수 있다.
공급자는 자신이 구현한 버전을 밝히고, simcase는 다른 버전을 이름을 밝혀 거부한다.

## 목적

Studio와 `simcase.run`이 돌릴 수 있는 물리를 모두 찾게 한다. 따로 설치한 패키지의 물리도
포함한다. Studio나 러너가 type 문자열을 직접 비교하지 않게 한다.

## 계약 (D1)

1. **공급자**
   - 공급자는 설치된 Python 배포판이다. entry point 그룹 `openphysics.providers`에 하나를 등록한다.
   - 그 entry point는 공급자 객체를 돌려주는 함수를 가리킨다. 공급자 객체에는 다음이 있다.
     - `name`(예: `"openphysics-fem"`). entry point 이름과 같아야 한다(소문자·숫자·`.`·`_`·`-`).
       `version`(빈 문자열이 아닌 문자열)
     - `protocol`: 구현한 프로토콜 버전, `1`
     - `kinds()`: 더하는 `registry.PhysicsKind`들 (지금 dataclass 그대로, 새 필드 없음).
       러너가 `simcase.run`의 진행 콜백을 받는 종류는 `accepts_on_event=True`로 두고, 그러면
       `run(doc, verbose, on_event=...)`로 불린다. 기본값 `False`(이 필드 전에 만든 모든 종류)이면
       러너는 전과 똑같이 불리고 콜백을 받지 않는다. `run`은 이 필드를 확인하며, 호출해 보고
       `TypeError`를 잡는 방식은 쓰지 않는다. 이벤트는 [simcase 개요](overview.md#python에서-사용)에 있다.
     - `manifest()`: Studio와 검사기가 쓸, 종류별 설명을 담은 JSON 데이터 (아래 4번)
2. **내장 공급자**
   - 내장 종류는 simcase 배포판이 직접 등록하는 공급자 `openphysics-fem`이다
     (`openphysics-fem = simcase.providers:builtin_provider`).
   - `registry.BUILTIN_MODULES`의 모듈이 등록하는 종류(모듈마다 `KIND`로 둠)를 감싸기만 한다.
     문서·결과·숫자는 그대로다.
   - 내장 공급자의 오류는 목록에 적지 않고 그대로 낸다. 내장 종류 없이는 어떤 문서도 돌지 않는다.
3. **발견**
   - 레지스트리를 처음 찾을 때(`registry.kinds()`, `kind_of`, `kind_of_type`, `physics_types`와
     이들을 쓰는 모든 것) 프로세스마다 한 번 불러온다. 내장 공급자를 먼저, 그다음 나머지
     entry point를 이름 순서로 불러온다.
   - 다음 경우 그 공급자는 빠지고, 오류와 함께 "쓸 수 없음"으로 표시된다.
     - entry point를 import하지 못하거나, 함수가 예외를 내거나, 배포판 메타데이터를 읽지 못한다.
     - 이름이 entry point 이름과 다르거나, 이미 불러온 공급자 이름(`openphysics-fem` 포함)과 같다.
     - 프로토콜 버전이 1이 아니다.
     - `kinds()`가 `PhysicsKind`가 아닌 것을 돌려주거나 `manifest()`가 잘못됐다(아래).
     - 종류 하나가 다른 종류가 주장한 type 문자열을 주장한다(두 종류 이름을 밝히는 `register`
       규칙). 또는 다른 공급자의 종류 이름을 쓴다.
     - 모듈이 `kinds()`가 돌려주지 않는 종류를 등록한다.
   - 공급자는 통째로 더해지거나 전혀 더해지지 않는다. 불러오는 동안 등록한 종류는 다시 지우고,
     모듈이 처음 찾기 전에 등록한 `kinds()`의 종류도 지운다. 실패해도 다른 공급자나 내장 종류는
     멈추지 않는다.
   - 두 공급자가 한 type을 주장하면 이름 순서로 앞선 것을 불러오고, 뒤의 것은 쓸 수 없음이 된다.
   - 공급자 밖에서 `registry.register`로 등록한 종류는 어느 공급자의 것도 아니다. 같은 이름의
     공급자 종류가 그 자리를 차지한다.
4. **manifest (데이터만)**
   - `manifest()`는 `{"kinds": {<종류 이름>: {...}}}`를 돌려준다. `kinds()`의 종류를 정확히 설명한다.
     종류마다 다음을 적는다.
     - `types`: 종류가 주장하는 type 문자열
     - `field`: "물리 추가" 목록을 묶을 분야(`electric`, `heat`, `electromagnetics`, `structure` …;
       소문자·숫자·밑줄)
     - `engine`: 푸는 엔진의 표시 이름
     - `process`: `"in_process"` 또는 `"worker"`. Studio와 검사기를 위한 선언이다. simcase는 아직
       worker 프로세스를 띄우지 않는다(D3). `run`은 종류의 러너를 부른 프로세스 안에서 부른다.
     - `ports`: 입력과 출력. 각각 `name`, `direction`(`"input"` 또는 `"output"`), `quantity`(physmat
       [양 레지스트리](../physmat/units.md)의 이름), `unit`(그 양의 SI 단위 기호, 문자열로 비교),
       `location`(`"node"`·`"element"`·`"grid"`·`"scalar"`. `"scalar"`는 메시나 격자 위에 있지 않은
       값으로, 값 하나 또는 모드마다 하나)을 가진다. 입력에는 `combine`(`"single"`
       또는 `"sum"`)도 있다.
     - `ui`(선택): 라벨·묶음·단위·슬라이더 범위 같은 데이터만 담는다. **Studio는 공급자의
       코드(JavaScript나 HTML)를 절대 불러오지 않는다.**
   - 모르는 키는 거부한다. manifest 전체가 JSON 데이터(문자열 키 객체, 목록, 문자열, 유한한 수,
     불리언, null)여야 하고 JSON 왕복 뒤에도 같아야 한다.
     `providers.check_manifest(manifest, kinds)`가 이 규칙을 적용하고, 잘못된 항목을
     (예: `kinds.thermal.steady2d.ports[0].unit`) 밝혀 `ProviderError`를 낸다.
5. **신뢰**
   - 공급자는 일반 설치 Python 코드다. 다른 패키지처럼 사용자 권한으로 돈다.
   - 목록은 공급자마다 이름·버전·배포판을 준다. 무엇이 설치됐는지 사용자가 알 수 있게 하기 위해서다.
6. **안정성**
   - 0.x 동안 기록된 프로토콜 1 표면은 새 프로토콜 버전으로만 깨지고, 프로토콜 2가 온 뒤에도 최소
     한 minor 릴리스 동안 프로토콜 1을 읽는다. 나머지는 불안정하다(위와
     [changelog](../../changelog.md#0x의-안정성) 참고).
   - 공급자는 자신이 구현한 프로토콜 버전(`protocol = 1`)을 밝힌다. simcase는 다른 버전을 이름을
     밝혀 거부한다.

D1에 넣지 않는 것: worker 프로세스(D3), 저장(D4), 어댑터 배포판(D5).
입력 포트와 `combine`은 [다중물리 문서](multiphysics_document.md)(D2)가 읽는다. 결합은 한 물리의
출력 포트를 다른 물리의 입력 포트로 나른다. 종류는 simcase 내부의 결합 훅으로 결합에 참여하는데,
이 훅은 아직 이 프로토콜의 일부가 아니다. 그래서 공급자의 종류는 입력 포트를 밝힐 수 있지만 아직
결합할 수는 없다.

## 프로토콜 1이 고정하는 것

아래는 0.x 동안 깨지지 않는 프로토콜 1 표면이다(위 참고). 이 저장소의 시험이 항목마다 고정한다.
하나라도 바뀌면 시험이 실패하므로 모르는 사이에 바뀔 수 없다. 이 목록 밖의 것은 약속하지 않는다.

기록은 simcase와 함께 배포되는 데이터 `simcase/provider_protocol_1.json`이며, 공급자를 불러오지
않고 읽는다.

```python
from simcase import providers

providers.PROTOCOL                 # 1, 이 simcase가 읽는 버전
providers.SUPPORTED_PROTOCOLS      # (1,), 읽는 모든 버전
providers.protocol_contract(1)     # 아래 기록(JSON 데이터). 다른 버전은 ProviderError
```

기록에 적혀 있고 시험이 실제 코드와 비교하는 것:

- entry point 그룹 `openphysics.providers`, 내장 공급자 이름 `openphysics-fem`, 공급자 이름 형식
  `[a-z0-9][a-z0-9._-]*`
- 공급자의 속성 `name`, `version`, `protocol`, `kinds()`, `manifest()`
- `registry.PhysicsKind`의 필드: 공급자가 반드시 주는 일곱 개(`name`, `types`, `precedence`,
  `validate`, `run`, `summary`, `result_types`)와 기본값이 있는 열 개 및 그 기본값(`fresh_output`
  false, `stage_refusal` None, `fallback` false, `accepts_mesh_limits` None, `accepts_on_event`
  false, `slots` None, `forms_03` None, `refuse_03` None, `coupling` None, `geometry_3d` false)
- `check_manifest`가 받아들이는 manifest: 키 `kinds`, 종류 키 `types`, `field`, `engine`,
  `process`, `ports`(필수)와 `ui`(선택), 포트 키 `name`, `direction`, `quantity`, `unit`,
  `location`(필수)과 `combine`(입력에만, 입력에서는 필수), `process`는 `in_process` 또는 `worker`,
  `direction`은 `input` 또는 `output`, `location`은 `node`, `element`, `grid`, `scalar`, `combine`은
  `single` 또는 `sum`
- `ProviderInfo.as_dict()`의 키(`name`, `version`, `distribution`, `protocol`, `status`, `error`,
  `kinds`)와 상태 `available`, `unavailable`

항목이 빠지거나 바뀌면 깨지는 변경으로 실패하고, 기록에 없는 항목을 코드가 더하면 기록되지 않은
추가로 실패한다. 기록은 손으로 고친다.

휠로 묶어 pip으로 별도 폴더에 설치한 시험 전용 공급자 배포판을 새 프로세스에서 entry point로 찾아
동작을 고정한다.

- 설치된 공급자는 `openphysics-fem` 다음에 entry point 이름 순서로, 메타데이터의 배포판 이름·
  버전·프로토콜과 함께 목록에 나온다.
- 그 종류는 `slots`로 읽은 format 0.3 문서를 Python에서, 그리고 `simcase validate`와
  `simcase run`으로 검사·실행하고, `simcase.result_types`는 그 결과 클래스를 돌려준다.
  `accepts_on_event`인 종류는 `simcase.run`의 진행 콜백을 받는다.
- Studio의 `/api/providers`가 그 공급자를 보여 준다.
- 가져오기에 실패한 공급자는 오류와 함께 사용 불가로, 다른 프로토콜 버전을 밝힌 공급자는 이
  simcase가 읽는 버전을 밝힌 오류와 함께 사용 불가로, 내장 type을 차지하려는 공급자는 사용
  불가로 나온다. 나머지 공급자와 내장 종류는 그대로 실행된다.

## 공급자 목록

```python
from simcase import providers

for p in providers.providers():          # 내장 먼저, 그다음 entry point 이름 순서
    print(p.name, p.version, p.distribution, p.status, p.error)

listing = [p.as_dict() for p in providers.providers()]   # JSON 데이터
```

`providers.providers()`의 항목은 `ProviderInfo`다. `name`, `version`, `distribution`, `protocol`,
`status`(`"available"` 또는 `"unavailable"`), `error`(예외 종류와 메시지, 없으면 None), `manifest`,
`kinds`(종류 이름들)를 가진다. `as_dict()`는 `name`, `version`, `distribution`, `protocol`,
`status`, `error`, 그리고 manifest의 종류별 항목인 `kinds`(쓸 수 없는 공급자는 비어 있음)를
돌려준다. 쓸 수 없는 공급자는 entry point 이름으로 표시된다. 공급자가 `version`과 `protocol`을
돌려준 적이 없으면 둘은 None이다.

`simcase.result_types(document)`는 문서에 대해 `simcase.run`이 무엇을 돌려줄지 답한다. 그 종류가
선언한 `result_types`, 곧 클래스의 튜플이다(예: `em.modes2d`는 `(simcase.RunResult,)`). `Document`나
원시 문서 트리를 받는다. 트리는 먼저 `Document.from_dict`로 읽으므로, 어떤 종류도 맡지 않거나
읽기가 거부하는 문서는 읽기 자신의 `DocumentError`를 낸다. Studio는 이것으로 화면이 보여 줄 수
없는 결과의 실행을 풀기 전에 거부한다.

## 내장 종류와 포트

내장 종류는 모두 프로세스 안에서 돌고 `galerkin`이 푼다. 포트는 그 종류의 모든 문서가 필드를
저장할 때(`results.save_fields`, 기본값 true. false이면 `fields.npz`를 쓰지 않음) 실행의
`fields.npz`에 포트 이름으로 저장하는 출력이다([저장되는 출력](overview.md#저장-출력)). node
포트는 메시 절점마다, element 포트는 요소마다 하나다(과도 이력은 시간 축 다음). 최소 목록이다.
종류는 선언한 것보다 많은 배열을 저장한다. 배포된 예제 문서 전부를 이 목록에 비춰 확인했다.

| 종류 | type | `field` | 출력 포트 (양, 단위, 위치) |
|---|---|---|---|
| `electric_joule` | `electric.steady2d`, `joule.steady2d`, `joule.temperature2d` | `electric` | `electric_potential` (V, node), `electric_field` (V/m, element), `current_density` (A/m^2, element), `joule_power_density` (W/m^3, element) |
| `mechanics` | `mechanics.elasticity2d`, `mechanics.thermoelastic2d` | `structure` | `displacement` (m, node), `strain` (1, element), `stress` (Pa, element) |
| `thermal.transient2d` | `thermal.transient2d` | `heat` | `temperature` (K, node), `heat_flux` (W/m^2, element); 출력 시각마다 한 행 |
| `thermal.steady2d` | `thermal.steady2d` | `heat` | `temperature` (K, node), `heat_flux` (W/m^2, element) |
| `thermal.steady3d` | `thermal.steady3d` | `heat` | `temperature` (K, node) |
| `thermal.transient3d` | `thermal.transient3d` | `heat` | `temperature` (K, node); study 시각마다 한 행 |
| `joule3d` | `joule.steady3d`, `joule.transient3d`, `electric.steady3d` | `electric` | `electric_potential` (V, node), `current_density` (A/m^2, element), `joule_power_density` (W/m^3, element) |
| `thermoelectric3d` | `thermoelectric.steady3d`, `thermoelectric.transient3d` | `electric` | `electric_potential` (V, node), `temperature` (K, node) |
| `mechanics.thermoelastic3d` | `mechanics.thermoelastic3d` | `structure` | `displacement` (m, node), `stress` (Pa, element) |
| `em.cavity3d` | `em.cavity3d` | `electromagnetics` | `resonant_frequency` (Hz, 모드마다 scalar) |
| `em.modes2d` | `em.modes2d` | `electromagnetics` | `effective_index` (1, 모드마다 scalar) |

[다중물리 문서](multiphysics_document.md)에서 내장 입력 포트를 읽습니다.

| 유형 | 입력 포트 (양, 단위, 위치, `combine`) | 사용 |
|---|---|---|
| `thermal.steady2d` | `heat_source_density` (joule_power_density, W/m^3, element, `single`) | `electric.steady2d`의 요소별 줄 발열을 체적 열원으로 적분 |
| `mechanics.thermoelastic2d` | `temperature` (temperature, K, node, `single`) | 절점 온도를 고정해 열팽창을 계산하고 온도도 저장 |
| `em.modes2d` | `temperature` (temperature, K, element, `single`) | 절점 온도를 삼각형마다 평균하고 n = n₀(λ) + (dn/dT)(T − T_ref)로 설정 |
| `thermal.steady3d` | `heat_source_density` (joule_power_density, W/m^3, element, `single`) | `electric.steady3d`의 사면체별 줄 발열을 열원으로 받음 |
| `thermal.transient3d` | `heat_source_density` (joule_power_density, W/m^3, element, `single`) | [과도 연구](multiphysics_document.md#켜고-끄는-전류)의 구간마다 `electric.steady3d`의 사면체별 줄 발열을 받음 |
| `thermal.conjugate3d` | `heat_source_density` (joule_power_density, W/m^3, element, `single`) | `electric.steady3d`의 도체 사면체별 줄 발열을 받음. 다른 영역은 0 |
| `electric.steady3d`(종류 `joule3d`) | `temperature` (temperature, K, node, `single`) | 전기 전도도를 계산할 온도를 받음. 이 종류의 다른 유형은 결합을 받지 않음 |
| `mechanics.thermoelastic3d` | `temperature` (temperature, K, node, `single`) | 절점 온도를 열변형에 쓰고 열은 풀지 않으며 그 온도를 저장 |
| `mechanics.thermoelastic3d` | `interface_force` (force, N, node, `single`) | `thermal.conjugate3d`가 그 온도와 함께 주는 유체의 힘을 받음. 절점마다 성분 셋 |

## 공급자 만들기

```toml
# 공급자 배포판의 pyproject.toml
[project.entry-points."openphysics.providers"]
my-physics = "my_physics.provider:provider"
```

```python
# my_physics/provider.py
from simcase import registry

class Provider:
    name, version, protocol = "my-physics", "0.1.0", 1

    def kinds(self):
        return (MY_KIND,)          # "my.type"을 주장하는 registry.PhysicsKind

    def manifest(self):
        return {"kinds": {MY_KIND.name: {
            "types": ["my.type"], "field": "heat", "engine": "my-solver", "process": "in_process",
            "ports": [{"name": "temperature", "direction": "output", "quantity": "temperature",
                       "unit": "K", "location": "node"}]}}}

def provider():
    return Provider()
```

종류에는 모든 종류에 필요한 것(계약 검증, 러너, 요약, 결과 형식, format 0.3 문서를 읽을 slot)이
필요하다. [새 물리 추가하기](../../architecture.md#새-물리-추가하기)를 참고한다.

## 시험

[`tests/simcase/test_providers.py`](../../../../../../tests/simcase/test_providers.py)는 내장 공급자
(같은 종류, 같은 순서, entry point, manifest, physmat 레지스트리와 예제 열두 개의 저장된
`fields.npz`에 비춘 포트, 그대로 내는 오류), 주입한 entry point와 경로 위의 시험 전용 배포판을
통한 가짜 공급자 발견, 위에 적은 실패 하나하나(처음 찾기 전에 등록한 종류 포함), 그리고 manifest
규칙 전부와 JSON 왕복을 확인한다.
[`tests/simcase/test_provider_contract.py`](../../../../../../tests/simcase/test_provider_contract.py)는
[`tests/simcase/data/provider_contract`](../../../../../../tests/simcase/data/provider_contract/README.md)의
시험 전용 공급자 배포판을 pip으로 설치해 새 프로세스에서 위 동작을 확인하고, 동작하는 공급자가
프로토콜 1의 manifest 키와 값을 모두 쓰는지 확인하며, 실제 프로토콜 표면을 기록과 비교한다.
