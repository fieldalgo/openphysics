# 문서 형식 0.3: 정확한 읽기, 슬롯 표, 진단

[English](../../../../../packages/simcase/document_format.md) | **한국어**

[문서 홈](../../index.md) · [simcase 개요](overview.md) ·
[physmat.units](../physmat/units.md)

상태: **형식 0.3의 공용 읽기가 들어왔고, 모든 종류가 형식 0.3만 읽습니다. 열(`thermal.steady2d`,
`thermal.transient2d`), 전기 전도·Joule 가열(`electric.steady2d`, `joule.steady2d`,
`joule.temperature2d`), 역학(`mechanics.elasticity2d`, `mechanics.thermoelastic2d`), 도파 모드
(`em.modes2d`), 직육면체 공진기(`em.cavity3d`)입니다.** envelope가 JSON 문자열 `"0.3"`인 문서가
여기 적은 읽기를 거칩니다. 어떤 종류든 형식 0.2 문서는 무엇을 대신 써야 하는지와 함께 이름을 밝혀
거부합니다(`E-FORMAT`). 종류는 하나씩 옮겨 갔습니다(열, 전기·Joule, 역학, `em.modes2d`,
`em.cavity3d`). 커널 인계의 내부 0.2 도우미는 마지막으로(C11b) 없앴습니다. 메셔와 모드 커널은 문서마다
그 정확한 값으로 만든 µm 프레임을 받습니다. 물리 슬롯 없이
등록한 종류는 그 0.3 문서를 `E-CONTRACT`("documents are not read in format 0.3 yet")로 거부합니다.

형식 0.3은 오늘의 문서 뼈대(`geometry`, `materials`, `physics.<이름>`, `mesh`, `study`,
`results`)를 그대로 두고 단위·이름 규칙이 요구하는 것만 바꿉니다.

- **차원이 있는 값은 모두 단위를 함께 씁니다.** 데이터시트처럼 `"200 GPa"`, `"25 degC"`,
  `"0.25 um"`로 씁니다. 차원이 있는 자리의 맨 숫자는 0도 포함해 `E-UNIT-MISSING`입니다
  (`"0 V"`). 무차원 값과 개수는 맨 숫자로 남습니다(`0.3`, `2`).
- **키는 등록부의 전체 물리량 이름입니다.** `thermal_conductivity`, `youngs_modulus`,
  `element_size`, `minimum_angle`. 단위 접미사와 기호는 쓰지 않습니다.
- **`units` 블록이 없습니다.** 형상 구성 요소마다 `length_unit`을 밝히고 그 맨 형상 숫자는 이
  단위로 읽습니다. 평면 구성 요소는 `depth`도 밝힙니다.
- **진단에는 코드가 붙고 버려지지 않습니다.** 진단 하나는 `{code, severity, path, message, fix,
  suggestions, acknowledged}`이며 `simcase validate`와 `simcase run`이 출력합니다.

단위, 메뉴, 코드, 정확한 변환은 [`physmat.units`](../physmat/units.md)의 것이고, 이 문서는
문서가 그것을 어떻게 쓰는지 적습니다.

## 읽기: 정확한 JSON

`simcase.reader`가 문서 텍스트를 읽습니다.

| 입력 | 결과 |
|---|---|
| 소수점이나 지수가 있는 숫자 | 그 텍스트의 `decimal.Decimal`(`0.1000000000000000000001`은 그 10진수 그대로) |
| 정수 | `int` |
| `NaN`, `Infinity`, 잘못된 JSON, 해독할 수 없는 바이트 | `E-JSON` |
| UTF-16이나 UTF-32 텍스트 | `E-JSON`("UTF-8로 저장하세요") |
| 맨 앞의 UTF-8 바이트 순서 표시 | 받아들이고 버림 |
| 어느 깊이에서든 중복 키 | 그 객체 경로의 `E-KEY-DUPLICATE` |
| 1000자를 넘는 숫자 리터럴, 또는 텍스트로 쓰면 그만큼 되는 Python 정수(`Document.from_dict`, `reader.read`) | 어떤 계산보다 먼저 그 경로의 `E-DOMAIN` |
| 숫자의 소수점 앞이나 뒤가 4,300자리를 넘는 수량 문자열 | 어떤 변환보다 먼저, 자릿수만 밝힌 그 경로의 `E-DOMAIN` |
| JSON 텍스트나 Python 객체(`Document.from_dict`, `reader.read`)에서 64단계를 넘게 겹친 객체와 배열(가장 바깥이 1단계), 형식 0.3 키가 없고 `json.loads`로 읽기에 너무 깊은 텍스트(`Document.load`, `Document.loads`, CLI) | `E-JSON`("the JSON nesting is too deep") |
| `-0`, `-0.0` | 해석한 트리에서 +0.0 |

형식 키가 없는 텍스트를 `json.loads`가 얼마나 깊이 읽는지는 플랫폼의 Python에 따라 다릅니다(Linux의
CPython 3.12는 5,000단계를 읽고, Windows Server 2022에서는 그런 텍스트가 너무 깊다고 거부되었습니다). 그래서
그런 텍스트가 거부되는 깊이는 플랫폼마다 다릅니다.

`Document.from_dict`는 Python 객체를 같은 방식으로 읽습니다. float은 가장 짧은 `repr`로 읽고
(`0.1`은 10진수 0.1), 유한하지 않은 float이나 문자열이 아닌 키는 `E-JSON`입니다.
`reader.dumps`는 같은 인수로 `json.dumps`가 쓰는 것을 쓰고, `Decimal`은 그 텍스트대로 씁니다.
`Decimal`이 없는 트리에서는 바이트가 같습니다.

## envelope

`"openphysics"`는 JSON **문자열** `"0.3"`이어야 합니다. 키가 없거나, 숫자 `0.3`이거나,
`"0.2"`나 다른 값이면 `openphysics`에서 `E-FORMAT`이고 읽기를 멈춥니다. 이 읽기는 형식 0.2
문서를 읽지 않습니다. 문서의 물리 유형이 오늘처럼 종류를 고르며, 아직 형식 0.3을 읽지 않는
종류는 `physics.<이름>.type`에서 `E-CONTRACT`로 거부하고, 어떤 종류도 맡지 않는 유형은 그 자리에서
이 릴리스가 읽는 물리 유형을 밝히며 `E-VALUE-FORM`입니다.

`couplings`가 있거나 물리 항목이 둘 이상의 종류에 속하는 문서는 [다중물리 문서](multiphysics_document.md)입니다.
이런 문서는 형식 0.3 위에 envelope `"openphysics": "0.3/multiphysics.1"`을 밝히며, 이런 모양의 `"0.3"`
문서는 envelope를 밝히며 `openphysics`에서 `E-FORMAT`입니다. 그 물리 항목은 각각 자기 종류가 여기
적은 대로 읽습니다.

최상위 키: `openphysics name geometry materials physics mesh study results display_units`.
`units`는 "units travel with each value"와 함께 `E-KEY-UNKNOWN`입니다. `display_units`(선택)는
물리량 이름이나 표시 묶음 `length`를 그 메뉴의 단위에 대응시킵니다. 어떤 값도 바꾸지 않고
표시(extent 줄)에만 씁니다.

## 슬롯 표

`simcase.slots`는 문서의 경로마다 슬롯 하나를 대응시킵니다. 구조 객체나 목록, 등록부 물리량(문서
자리나 재료 자리), 형상 숫자, `length_unit`, `depth`, 열거값, 이름, 재료 참조, 선택자, 참·거짓,
문자열, study 경로, 개수 목록, 확인(acknowledgement), 거부된 키 가운데 하나입니다. 공용 슬롯
(envelope, 세 가지 형상 형태, 재료, 메시, study, 결과)은 `simcase.slots`에 있고, 물리 종류마다
`physics.<이름>` 항목의 슬롯을 데이터로 가져옵니다(`PhysicsKind.slots`). 패턴 문법: 점으로 나눈
마디, 맵 키 하나는 `*`, 목록 항목 하나는 `[]`, 글자 그대로의 키는 `["a.b"]`, `physics.*` 뒤의
`{type}`은 그 유형의 항목, `geometry` 뒤의 `<rect>`, `<regions>`, `<v1>`은 그 형상 형태입니다.

```bash
python -m simcase.slots --check      # exit 1 when slot_table.json differs from the generator
python -m simcase.slots --write      # regenerate it (deterministic, sorted)
```

`slot_table.json`은 생성해 고정한 뒤 함께 배포하며, `tests/simcase/test_slots.py`가 `--check`를
돌립니다. 지금은 공용 슬롯만 있고 종류는 없습니다.

**훑기.** 작성된 경로마다 문서 순서대로 슬롯 하나가 정확히 맞아야 하며, 먼저 해당하는 규칙이 그
경로의 오류 하나를 정합니다.

1. 거부된 키는 그 키의 코드와 메시지(`units`; 재료 기록의 `base`; 하중 자리의
   `absolute_pressure`는 `E-ABSOLUTE-AS-LOAD`).
2. 알 수 없는 키는 그 경로의 `E-KEY-UNKNOWN`. 형제 이름, 형제 물리량의 등록부 기호와 거부 별칭
   (`E`는 `youngs_modulus`를 권함), 0.2 이름의 닫힌 표(`mesh.size`는 `element_size`를,
   `outward_flux_w_m2`는 `inward_heat_flux`를 알리고 값의 부호가 바뀐다는 것을 메시지로만
   알리며 fix로 주지 않음)에서 "did you mean"을 찾습니다.
3. 값의 형태: `E-VALUE-FORM`(숫자 자리의 참·거짓, 물리량 문자열 자리의 객체, 문자열 넷 이상의
   목록, `{"in_m": ...}`).
4. 값 자체는 `physmat.units`로 한 번 변환하며, 단위·메뉴·범위·타당 범위 코드를 그쪽이 냅니다.

그다음 필수 키(빠진 경로의 `E-KEY-MISSING`)와 아래 기본값을 봅니다.

## 값의 형태

| 형태 | 예 | 자리 |
|---|---|---|
| 물리량 문자열 | `"0.25 um"`, `"45 W/(m K)"` | 차원이 있는 스칼라 |
| 태그 배열 | `{"unit": "s", "values": [0, 0.1, 0.3]}` | 계열(`study.time`, sweep 값). [수분 형식](moisture3d.md#키)은 `study.time`에 `"maximum_step"`도 받습니다 |
| [단계로 적는 시각](#단계로-적는-연구-시각) | `{"unit": "ms", "start": 0, "stop": 20, "steps": 200}` | 모든 과도 종류의 `study.time` |
| 물리량 문자열 3개 이하의 짧은 목록 | `["0 um", "0.11 um"]` | 벡터(`position`, `traction`) |
| 성분 객체 | `{"x": "0 mm"}` | 변위 성분 |
| 주석 값 | `{"value": "4 J/(m^3 K)", "accept": {"W-MAGNITUDE": "manufactured solution"}}`; 벡터나 배열은 값 전체에 `{"value": ["0 m/s^2", "-0.01 m/s^2"], "accept": {…}}` | 모든 물리량 자리 |
| 맨 숫자 | `0.3`; 개수는 `2`(`2.0`은 안 됨) | 무차원 값과 개수 |
| 복소수 | `{"re": 4.0, "im": 0.04}`; `refractive_index` 안에서는 `{"n": 3.48, "k": 0.01}` | exp(−iωt) 규약; 허수부가 음수면 `E-GAIN` |

주석 값은 경고를 확인합니다. 경고는 그대로 출력·저장되며 그 이유와 함께 `acknowledged`로
표시됩니다. 오류는 확인할 수 없습니다.

### 단계로 적는 연구 시각

`study.time`은 `values` 대신 `start`, `stop`, `steps`를 받습니다. `steps`는 시각의 수가 아니라 고른 단계의 수입니다. 0에서 20 ms까지
200단계는 양 끝을 포함해 **시각 201개**이고, 로그에도 그렇게 적힙니다. 네 키가 모두 필요합니다.

- **시각**은 start + (stop − start) k / steps를 정확히 셈해 한 번만 반올림한 값입니다. 같은 십진 시각을 `values`에 나열한 것과 비트까지 같고,
  결과도 같습니다.
- **저장 파일:** `model.json`은 문서를 적은 그대로 둡니다. 해석한 문서, 저장된 `time`, 요약에는 `values`로 적었을 때처럼 시각 목록이 들어갑니다.
- **거부:** 이 키들과 함께 적은 `values`(`E-CONTRACT`), 빠진 키(`E-KEY-MISSING`, 단위는 `E-UNIT-MISSING`), 다른 키(`E-KEY-UNKNOWN`),
  정수가 아닌 `steps`나 단위 없는 수가 아닌 `start`와 `stop`(`E-VALUE-FORM`), `start`보다 늦지 않은 `stop`, 배정밀도로
  가를 수 없이 짧은 단계, 1,000,000을 넘는 단계(`E-DOMAIN`). 종류마다 둔 시각 수의 한도도 적용되며, 시각을 만들기 전에 확인합니다.
- [수분 형식](moisture3d.md#키)의 `maximum_step`은 `values` 옆에서처럼 이 키들 옆에도 씁니다. sweep 값(`study.values`)은 목록으로 적습니다.
- 이 형태가 생기기 전의 simcase는 이런 문서를 거부합니다(`study.time`의 `E-VALUE-FORM`).
- Studio는 이런 문서를 열고 검사하고 실행하며, 시각을 바꾸기 전까지는 적은 그대로 저장합니다. 시각을 고치는 편집기는 `values`로
  적습니다.

## 형상: 세 형태, 각각 `length_unit` 하나

| 형태 | 알아보는 법 | `length_unit` | `depth` |
|---|---|---|---|
| 평면 직사각형 | `geometry: {length_unit, depth, domain}` | `geometry.length_unit` | `geometry.depth` |
| 평면 영역 | `background`나 `shapes` 키 | `geometry.length_unit` | `geometry.depth`(2D); `zmin`/`zmax`가 있는 3D `domain`이면 `E-KEY-UNKNOWN` |
| 버전 1 구성 요소 | `"version": 1` | `geometry.components.<c>.length_unit` | `2d` 구성 요소의 `geometry.components.<c>.depth`; `axisymmetric`과 `3d`에서는 `E-KEY-UNKNOWN` |

3D 종류 다섯 개는 파일의 메시도 받습니다: [`geometry.mesh_file`](mesh_file.md).

- `length_unit`은 필수이며 `pm nm Angstrom um mm cm m in mil` 가운데 하나입니다. `µm`와 `Å`는
  문자 대응표로 읽습니다. `km`는 `E-UNIT-NOT-ACCEPTED`, `{"in_m": x}`는 `E-VALUE-FORM`입니다.
  구성 요소 형태에서 `geometry.length_unit`과 `geometry.depth`는 `E-KEY-UNKNOWN`입니다.
- `depth`는 길이(`"40 mm"`, `> 0`)이거나 깊이 1 m당을 뜻하는 `null`입니다.
- **형상 숫자**는 구성 요소 단위의 맨 숫자이며 1 pm 정수 격자에 한 번 올립니다
  (`physmat.units.length_to_pm`). 옮겨진 값은 `I-PM-ROUNDING`(1e-3 pm 미만)이나
  `W-PM-ROUNDING`입니다. 해석한 트리에서 형상 숫자는 그 pm 개수의 `pm_to_m`이며, 메시 생성기도
  같은 격자 값을 받으므로 옮겨진 숫자는 진단이 알린 저장 값 자리에 메시됩니다. 평면 블록에서 직사각형의 먼 쪽 변(`x + w`, `y + h`)은 한 번 반올림하고, 저장하는 크기는 거기까지의 거리입니다. 배정도 수의 반올림만큼만 비켜 두 pm의 한가운데에 있는 변은 그것이 닿는 벽처럼 한가운데로 봅니다. 원의 변(`cx + r`)은 그렇지 않습니다. `cx`와 `r`을 따로 반올림하므로, 1 pm보다 잘게 적은 원은 벽에 닿게 그려도 1 pm 옆에서 끝날 수 있습니다. 또 평면 블록에서 배정도 수의 반올림만큼만
  다른 두 좌표는 하나로 보며 영역의 벽을 먼저 따릅니다. `x: -2.6, w: 4.8`은 `xmax: 2.2`에서 끝납니다. 그보다 넓은 틈은 그대로 둡니다.
  원이나 한 축에 서로 다른 값이 64개를 넘는 다각형에서는 맨 바깥의 둘만 뒤의 도형이 맞출 자리로 기억합니다.
- **버전 1 블록**([형상 문서](geometry_document.md))은 문법을 그대로 두고 구성 요소마다 읽습니다.
  각 구성 요소의 숫자와 식 안의 리터럴은 그 구성 요소의 `length_unit`이므로 두 구성 요소가 다른
  단위를 쓸 수 있습니다. 형상 `parameters`는 모든 구성 요소 밖에 있고 단위를 함께 씁니다. 길이
  파라미터의 `value`와 `range`는 물리량 문자열(`"0.5 um"`)이나 다른 파라미터의 식입니다. 맨
  길이 값은 `E-UNIT-MISSING`, 단위처럼 읽히는 파라미터 이름(`nm`, `h`, `bar`)은 `E-ID-CLASH`, 식
  안의 단위(`"220 nm + gap"`)는 `E-EXPRESSION-KIND`("declare a parameter"), 파라미터 식에서
  길이에 더한 맨 숫자는 `E-UNIT-MISSING`입니다. 파라미터 값은 정확한 피코미터이므로 설계 속도
  V = dx/dp는 0.2와 같은 수입니다.
- **요소 크기**는 식이 아닌 물리량 문자열입니다. 배경, 도형, 형상 요소, `mesh`, 메시 제어의
  `element_size`(오늘의 `mesh_size`와 `size`)입니다.
- 형상 수준의 경고는 평면 블록이나 구성 요소의 `accept`(`{"W-GEOMETRY-SCALE": "<이유>"}`)로
  확인합니다.
- 물리 항목이 스스로 내는 경고(확인, 메시, 해석, 결과에서 나는 것)는 그 물리 항목의 `accept`로 인정합니다:
  `physics.<name>.accept: {"W-THIN-FILM": "<이유>"}`. 모든 물리 종류가 받습니다. **그 항목이 내는 같은 코드의 경고를
  모두 인정하며**, 나중 실행에서 처음 나오는 것도 포함합니다. 보통 범위를 벗어난 값(`W-MAGNITUDE`)과 아래의 교차 검사에는 미치지 않으므로, 그것은 값 옆이나
  형상에서 인정하십시오. 자리가 틀린 `accept`는 경고를 인정하지 못하며, `I-ACCEPT-UNUSED`가 그 사실과 적을 자리를 알립니다.

## 재료

`materials: {<이름>: <기록>}`은 오늘과 같습니다. 로컬 이름은 `:`이 없는 비어 있지 않은 문자열입니다
(`E-ID-CLASH`). 기록의 키는 등록부 물성 이름(`thermal_conductivity`,
`volumetric_heat_capacity`, `electrical_conductivity`, `youngs_modulus`, `poisson_ratio`,
`linear_expansion_coefficient`, `mass_density`, `refractive_index`,
`relative_permittivity`, `relative_permeability`)과 `source`입니다. 있는 물성은 모두 변환·검사하며,
실행의 어떤 물리도 읽지 않는 물성은 `I-UNUSED-PROPERTY`입니다. 이번 릴리스가 읽지 않는 등록부
물성(`shear_modulus`, `bulk_modulus`, `elasticity_tensor`, `mean_linear_expansion_coefficient`,
`volumetric_expansion_coefficient`, `specific_heat_capacity`, `loss_tangent`,
`reference_resistivity`)은 `E-CONTRACT`, `base`와 `description`은 `E-KEY-UNKNOWN`입니다.
`refractive_index`는 셀마이어 모델 형태 `{"model": "sellmeier", "constant", "terms":
[{"strength", "resonance_wavelength_squared"}], "valid": {"vacuum_wavelength": [lo 또는 null,
hi]}, "reference_medium": "vacuum"}`도 받습니다.

**재료 참조**는 로컬 이름이거나(자기 기록으로만 풀리며, 없으면 `E-MATERIAL-UNKNOWN`이고 라이브러리
이름이면 `"physmat:<Name>"`을 권함) `physmat:<Name>`입니다. 후자는 대소문자 접기나 별칭 없이
`physmat.names()`, `physmat.thermomechanical_names()`, `physmat.temperature_table_names()`와 정확히 맞춥니다(`E-LIBRARY-UNKNOWN`과 "did you mean": `physmat:sio2` →
`physmat:SiO2`). 어떤 라이브러리 참조를 쓸 수 있는지는 종류마다 정합니다(도파 모드: 모두; 공진기:
`physmat:vacuum`; 정상 열전도: `thermal_conductivity`가 상수인 라이브러리 재료, 그 300 K 핸드북 값 또는 열·기계
레코드의 출처 있는 293.15 K 값([열 영역](thermal_regions2d.md)), 또는 [`temperature_table`](thermal_conductivity_table.md#physmat의-표)로 읽는 physmat 온도 표; 과도 열·전기·Joule·고체 역학: 없음, `E-CONTRACT`; [전체 표](../../modeling/materials.md#라이브러리-재료를-문서에-넣기)). 출처가 온도를 밝히지 않은 라이브러리
기록은 그 참조에서 `I-DATUM-ASSUMED`입니다.

## 기본값

차원이 있는 값에는 기본값이 없습니다. 읽기는 아래 기본값만 적용하고 각각을 `defaults_applied`에
`{path, value, reason}`으로 남기며, 작성된 트리는 바꾸지 않습니다.

| 경로 | 기본값 |
|---|---|
| `materials` | `{}` |
| `geometry.shapes`(평면 영역) | `[]` |
| `mesh.minimum_angle`(`mesh.element_size`가 있을 때) | `"28 deg"`; 최대 `"33 deg"` |
| `mesh.element_count_limit`(`mesh.element_size`가 있을 때) | `600000` |
| `materials.*.refractive_index.constant` | `1` |
| 종류마다의 기본값(`name`, `study`, `results`, 개수, 경계 조건) | 그 종류와 함께 |

종류는 풀이에 쓰지 않는 기본값을 빼고 보고할 수 있습니다. `iteration.method: "newton"`인 `joule.temperature2d`
문서는 SI 트리에 `iteration.relaxation_factor` 0.5를 그대로 갖지만 `defaults_applied`와 `explain`에는 적지
않습니다([전기·Joule](electric_joule.md)).

## 교차 검사와 extent 줄

메시를 만들기 전에 형상 구성 요소마다 그 숫자가 무엇을 뜻하는지 말하는 **extent 줄**이 하나씩
나옵니다.

```text
geometry (length_unit mm): 40 mm x 20 mm = 0.04 m x 0.02 m; depth per metre (null); element_size 2 mm, about 760 triangles
```

직사각형은 `subdivision_count 32 x 16 = 1024 triangles`로, 공진기는
`cavity size x f/c = ...`로 끝납니다. 그다음 검사는 다음과 같습니다.

| 코드 | 조건 |
|---|---|
| `E-MESH-ESTIMATE` | 추정 삼각형 수(영역의 2A/h², 자기 크기를 가진 도형·형상 요소·제어마다 같은 값, `em.modes2d`의 반경 grading)가 `mesh.element_count_limit`를 넘음. 메시지는 적당한 수를 주는 `length_unit`을 알림. 제곱할 수 없을 만큼 작은 크기는 무한 개수가 되어 이 코드를 받고, 제곱이 double을 넘는 크기는 그 크기의 경로에서 `E-DOMAIN`, double로 계산할 수 없는 grading은 `mesh.grading`에서 `E-DOMAIN` |
| `E-MESH-FILE` | `geometry.mesh_file`의 파일을 읽을 수 없거나 그 메시를 쓸 수 없음([검사하는 것](mesh_file.md#검사하는-것)) |
| `E-MESH-UNJOINED`, `W-MESH-UNJOINED` | 메시 파일의 물체들이 절점을 함께 쓰지 않고 맞닿음: 거부하며, `"unjoined": "intended"`이면 경고([맞닿은 물체](mesh_file.md#맞닿거나-겹친-물체)) |
| `E-MESH-COUNT` | 만든 메시가 개수 한도를 넘음. 아무것도 돌려주거나 풀지 않음. 3D 구성 요소의 메시(meshloom 또는 builder 경로)의 사면체 수가 `mesh.element_count_limit`를 넘거나(메시 전에는 이 한도를 추정값에만 대어 봄. 메시지는 사면체 수, 한도, 추정값을 알림), `mesh.element_size`에서 `mechanics.thermoelastic3d` 메시의 변위 미지수(3 × 절점)가 그 종류의 한도를 넘거나(메시지는 절점 수, 미지수, 한도를 알림), 2D나 축대칭 메시가 메셔의 한도인 300,000점에 닿음 |
| `W-GEOMETRY-SCALE` | 추정이 10 미만; 또는 `length_unit`이 `m`이고 형상 숫자가 모두 정수이며 대각선이 10 m를 넘음(밀리미터를 미터로 씀); 또는 진공 파장이 있을 때 가장 작은 형상이 파장의 1e-3..1e3 밖이거나 영역이 1e4를 넘음 |
| `W-GEOMETRY-GAP` | x나 y에 나란한 두 도형의 변, 또는 도형과 영역의 변 사이에 2D 구성 요소의 긴 쪽의 3e-4 이하로 가는 틈이 있고, 그 구성 요소의 틈에 드는 삼각형이 모두 약 1,000개 이상임: 대개 치수를 반올림한 탓. 메시 전에 두 변, 폭, 틈에 드는 삼각형 수를 알림([가는 틈](thermal_regions2d.md#메시와-풀이)). `accept`는 구성 요소에 적음 |
| `W-SELECTION-VOID` | 선택이나 `boundary_tags`의 `{"between": [A, "exterior"]}`가 빈 공간에 닿은 A의 바깥 면(2D는 변)을 빼놓음. 뺀 몫과, 그 면까지 고르는 선택을 알려 줌([선택 규칙](geometry_document.md#선택자-규칙동결)). `accept`는 구성 요소에 적음 |
| `W-CURVED-VOLUME` | 메시한 뒤: 요소가 커서 원통이나 구의 메시 부피가 그린 것보다 2 % 넘게 작음(유체가 흐르는 둥근 관, 전류가 유도되는 원통, 역학의 막대는 1 %, 전류가 유도되는 구는 1.2 %). 줄어든 몫과, 그것을 문턱 아래로 줄이는 요소 크기를 알려 줌([표본화](geometry_engine3d.md#일반-원통과-구슬라이스-5)). `accept`는 구성 요소에 적음 |
| `W-CELL-MESH` | 균질화 문서의 메시가 유효 텐서를 구하기에 성김: 성분이나 계수가 3 %쯤 이상 틀리거나, 평평한 면이 굽은 개재물 사이의 틈을 넓힘. 풀이 뒤 `mesh.element_size`에 ([어림과 확인](homogenization.md#메시-경고)) |
| `W-CAVITY-SCALE` | 공진기 크기 × 목표 주파수 / c가 0.1..100 밖 |
| `W-TRANSIENT-OVERSHOOT` | 과도 열을 푼 뒤: 열을 빼는 것이 없는데 온도가 모든 시작·지정·주위 온도보다 풀이의 온도 폭의 1 % 넘게 낮거나, 열원이 없는데 그만큼 높음. 요소에 비해 시간 단계가 너무 짧음([과도 열](thermal_transient2d.md#경계-표본과-초기-일치)). 배수면 옆의 간극 수압에도 냄([다공성 매질](porous2d.md#걸음의-경고)) |
| `W-TIME-STEP` | 과도 열, 과도 줄 가열, 과도 열전이나, 경계로 유량을 지정하지 않은 과도 유동을 푼 뒤: 이웃한 단계에서 어림한 시간 오차가 온도 폭이나 가장 큰 속력의 2.5 %를 넘음. 메시지가 시각, 크기, 더 짧은 단계를 줌([긴 단계](thermal_transient2d.md#긴-단계의-시간-오차), [유동](transient_flow.md#결과)). 상변화 실행 뒤: 다른 단계로 다시 푼 결과가 상이 바뀐 부피의 최댓값의 2 %보다 더 다름. 메시지가 어림값, 그 시각, 단계 수를 줌([시간 단계 점검](thermal_phase_change3d.md#시간-단계-점검)); 또는 걸음이 길어 손실이나 전압이 5 % 넘게 틀릴 수 있는 정현 구동의 `em.transient_eddy3d` 문서([3D 과도](em_transient_eddy3d.md#시간-간격이-충분히-짧은가)); 또는 어림이 움직인 유체의 부피나 압력 폭의 4 %를 넘는 과도 다공성 매질([다공성 매질](porous2d.md#걸음의-경고)); 또는 `"fixed"` 걸음의 오차 어림을 더한 값이 한 화학종의 가장 큰 농도의 4 %를 넘는 `species.transport2d` 문서([화학종](species_transport2d.md#결과)) |
| `W-WAVEFORM-SAMPLING` | 과도 유동 문서의 시간 표에서 연구 시각이 충격량을 5 % 넘게 놓치거나 더함([유동](transient_flow.md#결과)); 한 주기의 걸음이 20개보다 적은 준정전 문서의 정현파([준정전](em_electroquasistatic2d.md#경고)). 검증에서 `study.time`에 |
| `W-SOURCE-RESOLUTION` | 정상 열을 푼 뒤: 영역에서 생긴 열이 요소 하나 안에서 온도를 온도 폭의 1.5 % 넘게 휘게 하는데 선형 요소는 이를 담지 못함. 메시지가 쓸 요소 크기를 줌([얇은 층에서 생기는 열](thermal_regions2d.md#얇은-층에서-생기는-열), [Joule 문서](electric_joule.md#전류의-열에-견주어-너무-거친-메시)) |
| `W-CONDUCTIVITY-RESOLUTION` | 정상 열을 푼 뒤: 요소는 평균 온도의 열전도도를 쓰는데 `thermal_conductivity`의 온도 표가 요소 하나 안에서 너무 많이 바뀌어 열량이 크게 틀릴 수 있음. 메시지가 영역과 온도를 줌([급히 바뀌는 표](thermal_conductivity_table.md#급히-바뀌는-표)). 정상 Joule 풀이 뒤에는 `electrical_conductivity`에 대해 같은 말을 하고 전류의 오차를 어림해 줌 |
| `W-THERMAL-RUNAWAY` | 온도에 따른 전도도로 정상 Joule을 푼 뒤: 이 전압이나 전류에는 정상 상태가 없는 듯하거나, 정상 상태가 있는 가장 큰 값에서 약 0.5 % 안에 있음([열폭주](electric_joule.md#정상-상태가-없는-경우-열폭주)). 정상 열전 풀이 뒤에는 끝이 가까운데 메시가 거칠어 그 자리를 알 수 없음([열전](thermoelectric3d.md#정상-상태가-없는-경우)) |
| `W-DEPTH-RATIO` | 깊이와 면내 대각선의 비가 1e-6..1e6 밖 |
| `W-MESH-INPUT-UNUSED` | 문서에 `mesh.grading`이 있지만 읽는 물리가 없음. 이 키로 메시를 조절하는 것은 `em.modes2d`뿐이고, 다른 2D 종류의 메시는 키가 없는 것과 같게 만들어짐. 키를 지우고, 촘촘히 하려면 버전 1 형상 블록의 `mesh.controls`나 더 작은 `element_size`를 쓸 것. `em.modes2d` 항목이 함께 있는 문서에서는 경고하지 않음. `accept`로 인정할 수 없으니 키를 지울 것. 넓이가 없는 선분의 `element_size`와, 메시하는 영역과 닿지 않는 빈 곳(3D에서는 모든 빈 곳)의 `element_size`에도 같은 코드를 냄: 거기서는 크기가 효과가 없음. 이것은 값에서 인정할 수 있음 |
| `W-MESHER-MISSING` | `simcase validate`에서만: `3d` 구성 요소가 `layers` 한 벌이 아니어서 meshloom이 필요한데 설치되어 있지 않음. `run`은 거부함. 종료 코드는 0 그대로(다른 경고처럼 `--strict`에서는 3). 단순한 상자면 meshloom 없이 되는 `layers` 피처를 문구에 적음 |
| `W-SHALLOW-DEPTH` | `depth`가 벽 사이 폭의 몇 배가 되지 않아, 바닥과 천장이 압력 손실을 10 % 넘게 키울 평면 `flow.stokes2d`나 `flow.navier_stokes2d` 실행 ([얕은 통로](flow2d.md#얕은-통로-2d에는-바닥과-천장이-없습니다)) |
| `W-LAMINAR-LIMIT` | `flow.navier_stokes2d`, `fsi.steady2d`, `fsi.transient2d`를 푼 뒤, 그리고 한쪽 끝에 고른 속도를 준 `flow.navier_stokes2d` 문서를 읽을 때: 관, 환형관, 평면 채널의 레이놀즈 수(평균 속력과 수력 지름)가 2300을 넘어, 실제 흐름은 대개 난류이고 층류 답이 실제 압력 손실이나 고체가 받는 힘이 아닐 수 있음. 결과는 그대로 돌려주고 종료 코드도 0 그대로임(다른 경고처럼 `--strict`에서는 3) |
| `W-DESIGN-UNIFORM` | `mechanics.topology2d`와 `mechanics.topology3d`: 설계가 거의 고른 채로 멈춤. 최적화 뒤 `physics.<name>.relative_tolerance`에 ([실행이 설계에 대해 알리는 것](mechanics_topology2d.md#실행이-설계에-대해-알리는-것)) |
| `W-FILTER-RADIUS` | `mechanics.topology2d`와 `mechanics.topology3d`: `filter_radius` 안에 든 다른 삼각형이 평균 3개(사면체는 1개)보다 적어, 필터가 거의 일하지 않고 설계가 메시에 따라 달라짐. 설계는 돌려줍니다. 요소 크기의 두 배 이상을 쓰세요 |
| `W-CONVECTION-CORNER` | 대류 경계가 고정 온도와 만나는 열, 줄 발열, 열전, 복합 열전달, 부력 유동, 열탄성, 유도 가열 풀이의 결과에서, 모서리의 요소가 열전달 계수나 모서리의 각에 비해 거칠어 어림으로 대류 열량의 5 %보다 많은 열이 더 지나감. 5 % 아래로 내리는 요소 길이를 알려 주며, `heat_transfer_coefficient`에서 받아들임([고정 온도 옆의 대류](thermal_regions2d.md#고정-온도-옆의-대류)) |
| `W-ITERATION-LIMIT` | `mechanics.topology2d`와 `mechanics.topology3d`: 설계 변화가 `relative_tolerance` 이하로 줄기 전에 갱신이 `iteration_limit`(0보다 큼)에서 끝남. 설계는 돌려주지만 최적해가 아닙니다. 한도를 늘리세요 |
| `W-SATURATION` | 전류나 자석의 자기장(정자기, 와전류, 유도 가열, 회전기, 움직이는 도체. 자신의 전류가 없는 `em.eddy_current_axisymmetric`은 제외)을 푼 뒤: `relative_permeability`를 100 이상의 상수로 준 영역이 부피의 1 % 이상에서 2 T를 넘음. 거의 모든 강자성 재료가 포화하는 값임([한계](em_magnetostatics2d.md#포화를-넘은-철)) |
| `W-PRESCRIBED-FLOW` | 2D나 3D 유동, 유체–구조를 푼 뒤, 두 이름이 함께 갖는 점이 먼저 적힌 이름의 속도를 갖고 고체와 함께 갖는 점은 멈춰 있어 유량이 `prescribed_velocity`와 다름. 입구가 1 % 넘게 다르면 요소가 너무 적은 것이니 벽 근처 메시를 촘촘히 하세요. 벽으로 가장 큰 지정 유량의 1 %를 넘게 지나가면 입구를 그 벽보다 먼저 적은 것입니다. 벽을 먼저 적으세요. 입구를 먼저 적는 것은 벽이 입구의 속도와 나란하고 입구의 유량 경고가 날 때만입니다. `thermal.conjugate2d`와 `thermal.conjugate3d`에서는 순서가 상관없습니다. 더 느린 이름이 그 점을 갖습니다. 결과는 돌려줍니다 |
| `W-ACTUATION-MESH` | 한계 전압이, 삼각형을 모두 넷으로 나눈 메시의 것보다 1.5 % 넘게 높은(위험한 쪽) `em.electrostatic_actuation2d` 실행. 풀이 뒤에 `physics.<name>`에서 ([정전 구동과 메시](em_electrostatic_actuation2d.md#한계를-내기에-너무-거친-메시)) |
| `W-CHECK-FAILED` | 실행 뒤에 다시 풀어 보는 검사(거친 메시, 긴 시간 걸음, 작은 변형률 이론, 골조의 부재 나눔의 오차, 열폭주)가 거부되거나 메모리가 모자람: 결과는 그대로 돌려주지만 그 오차는 알지 못함. 풀이기가 말한 까닭을 문장에 적음 |
| `W-MESH-CHANGE` | `results.mesh_check`가 있는 결과의 변위(강체 운동을 넣거나 뺀 채로)나 온도, 또는 상한이 없는 점에서 떨어진 최대 응력이나 최대 열유속이 두 메시 사이에서 5 % 넘게 달라짐: 메시가 옳다고 확인되지 않음. `mesh.subdivision_count`나 `mesh.element_size` 경로에서 다음에 시도할 메시를 알림([판과 쉘](mechanics_shell.md#메시가-충분히-고운가), [열·탄성](mesh_check.md)). 3D에서는 최대 응력이나 최대 열유속에만 |
| `W-PEAK-UNBOUNDED` | `results.mesh_check`가 있는 열·탄성 결과의 최대 응력이나 최대 열유속이, 정확한 값에 상한이 없는 모서리·지지의 끝·재료 경계의 모서리(3D에서는 모서리선이나 경계선)에 있고 그곳에서 커져야 하는 만큼 커짐: 메시를 곱게 해도 자리 잡지 않으므로 인용할 수가 아님([규칙](mesh_check.md#최대-응력과-최대-열유속)) |
| `W-PRESSURE-UNCERTAIN` | 2D나 3D 유동을 푼 뒤. 복합 열전달, `species.transport2d`, `fsi.steady2d` 문서의 유동도 마찬가지(유체–구조에서는 고체가 받는 하중임). 반올림 때문에 어느 영역의 압력이나 `reaction_force`가 그 눈금의 약 1e-4보다 크게 불확실함. 영역의 나머지보다 훨씬 얇은 채널이나 크게 다른 점도가 있을 때 생김. 문구는 크기와, 기준 높이만 불확실한지 압력 차이도 그런지 말함. 결과는 그대로 돌려줌. `simcase run --strict`는 결과를 쓰고 3으로 끝남([압력의 오차](../galerkin/stokes.md#압력의-오차)) |
| `W-CELSIUS-AS-KELVIN` | 다른 절대 온도가 250 K 이상인데 K나 mK로 쓴 절대 온도가 150 K 미만. 온도 목록(연구 시각마다 주는 고정 온도 목록, 표의 온도 축, `valid` 범위)은 그 경로에서 한 번 경고하며, 축은 모든 점이 150 K 미만일 때만 경고합니다. 250 K 조건에는 고정 온도 목록은 원소 하나하나를, 축이나 범위는 모든 점이 150 K 이상일 때만 셉니다([목록](#목록에서-k로-쓴-섭씨-값)). `thermal.phase_change2d`나 `thermal.phase_change3d` 문서에서는 다른 온도와 상관없이 그런 온도가 150 K 미만이면 경로마다 한 번 경고하며, 연구 시각마다 주는 목록은 값 하나하나를 봅니다([범위 경고](thermal_phase_change2d.md#범위-경고)) |
| `W-MATERIAL-PAIR` | 한 재료나 한 물리 항목의 물성 가운데 균질한 보통 재료에는 함께 없는 것. 영률 200 GPa 옆의 밀도 7.85 kg/m³ 등. 틀렸을 가능성이 가장 큰 값의 자리에, 맞을 값과 함께 나온다([아래](#함께-있을-수-없는-물성)) |
| `E-TEMPERATURE-NONPOSITIVE` | 과도 3D 결과의 풀이 온도가 0 K 이하. 돌려주기 전에 `physics.<name>`에서 거부하며, 메시지는 가장 낮은 값, 그 시각, 그 절점 위치를 알림(유한하지 않은 온도는 그 전에 `E-CONTRACT`로 거부) |
| `W-PHASE-STEP` | 한 걸음 안에서 절점(영역 형식에서는 녹는 영역의 절점)의 5 %보다 많이 완전 고체에서 완전 액체로(또는 그 반대로) 바뀌거나, 녹는 재료의 10 %보다 많이 녹거나 언 `thermal.phase_change2d` 결과. `study.time`에서, 가장 나쁜 걸음의 끝 시각과 비율, 한계를 넘은 걸음 수를 밝힘([상변화](thermal_phase_change2d.md#결과)) |
| `W-PHASE-INEXACT` | 어떤 걸음이 부정확한 Newton 방향(엔진의 직접 풀이 대체 크기보다 커서 받아들여지지 않은 반복 선형 풀이)을 쓴 `thermal.phase_change3d` 결과. `study.time`에서, 개수와 걸음을 밝힘([3D 상변화](thermal_phase_change3d.md#결과)) |
| `W-PHASE-BOUNDS` | 열원이나 열유속이 열을 더하거나 빼지 않는 쪽에서 풀이 온도가 시작·고정·주위 온도의 범위를 벗어났다고 엔진이 경고한 `thermal.phase_change3d` 결과. `physics.<name>`에서, 엔진의 문장과 해당하는 원인과 함께. 거부가 아니라 경고이며, 메시가 엔진의 Kuhn 상자 메시가 아니므로 평범한 실행에서도 나올 수 있음([3D 상변화](thermal_phase_change3d.md#결과)) |
| `I-PHASE-CONDUCTION-ONLY` | 어떤 영역이 녹는 `thermal.phase_change3d` 결과: 녹은 부분을 유동 없이 전도만으로 모형화하며, 옆이나 아래에서 가열한 녹은 부분은 몇 배 빨리 녹을 수 있음. `physics.<name>`에서([전도만](thermal_phase_change3d.md#전도만)) |
| `I-PHASE-HEAT-STEP` | 상변화가 있는 `thermal.phase_change3d` 실행: 절점에서 옮긴 열에서 가장 큰 걸음의 비율 S와 그 걸음, 끝 시각. `study.time`에서; 오차 추정이 아니며 한계가 없음([S 읽기](thermal_phase_change3d.md#s-읽기)) |
| `I-PHASE-NOT-REACHED` | 어느 절점도 액체 비율을 바꾸지 않는 `thermal.phase_change3d` 실행의 녹는 영역. `physics.<name>`에서, 가장 높은(액체로 시작하면 가장 낮은) 절점 온도를 고상선(또는 액상선)과 견주거나, 녹는 범위 안에서 시작했으면 부분적으로 녹은 채로 남는다고 밝힘([3D 상변화](thermal_phase_change3d.md#결과)) |
| `I-TIME-STEP-NO-VERDICT` | 시간 단계 점검이 판정을 내리지 않는 상변화 실행. `study.time`에서 까닭을 줌: 단계 하나, 상이 바뀐 곳 없음, 바뀐 양이 1 % 미만, 바뀐 영역이 셀 25개보다 얕음([시간 단계 점검](thermal_phase_change3d.md#시간-단계-점검)) |
| `I-TIME-STEP-CHECK-OFF` | 시간 단계 점검 없이 돈 상변화 실행: `time_step_check: false`, 또는 점검을 건너뛰는 스윕·맞춤·최적화·불확도 점. `physics.<name>.time_step_check`에서([시간 단계 점검](thermal_phase_change3d.md#시간-단계-점검)) |
| `E-SOLVE` | 수렴하지 않은 `thermal.phase_change3d` 걸음. `study.time`에서, 시간 인덱스, 시각, 엔진의 이유를 밝힘. 부분 결과 없음([3D 상변화](thermal_phase_change3d.md#문서)) |
| `I-SELECTION-EMPTY` | `"optional": true`인 선택이나 경계 태그, 또는 그 안의 `any` 구성원이 아무것도 고르지 못함. 그 경로에서 하나씩 알림([빈 결과](geometry_document.md)) |
| `W-TOP-IS-A-SIDE` | 판 층의 `layers` 피처 하나로 된 3D 구성 요소에서 윗면과 아랫면은 `z1`과 `z0`인데 물리가 옆면 `top`이나 `bottom`을 쓰고, `z0`이나 `z1`이 어디에도 없거나, 지지(성분별 지지인 `prescribed_displacement`도 포함)가 아닌 한 키가 두 옆면 중 하나만 쓰면서 그 이름으로 뜻했을 면을 쓰지 않음(`z1` 없는 `top`, `z0` 없는 `bottom`). 그 키의 경로에서 알림. 구성 요소에 `"accept": {"W-TOP-IS-A-SIDE": "<까닭>"}`을 적어 인정하며, 문서의 모든 키에, 나중에 더한 키에도 미침. `bottom`에만 지지를 주고 하중은 `z1`에 준 문서는 알리지 못함([메시 경로](thermal_steady3d.md#메시-경로)) |
| `W-REGION-COVERED` | 도메인보다 큰 2D 모양이 도메인을 모두 덮어, 배경이나 재료가 다른 앞선 모양, 구멍이 하나도 남지 않음. 그 모양의 경로에서 이름을 대며, 형상이나 구성 요소의 `accept`로 인정함. 여러 모양이 함께 덮는 것은 알리지 않음 |
| `I-REGION-COVERED` | 도메인과 꼭 같은 크기의 사각형이 그렇게 덮음. 일부러 그랬을 수 있어 알림으로만 함 |
| `I-SHAPE-CLIPPED` | (3D에서는 재료가 있는 상자도) 2D 사각형이나 사다리꼴이 도메인 밖으로 나가 도메인에서 잘림. 그 모양의 경로에서 모양과 도메인의 범위를 함께 알림. 대칭면에서 일부러 자르는 일이 많은 원과 다각형은 알리지 않음 |
| `I-LAYER-CLIPPED` | `layers` 피처 하나로 된 3D 구성 요소에서 `domain`이 층 하나를 다 담지 못함: 층 안이나 그 아래에서 끝나거나, 층 안이나 그 위에서 시작함. 그 층의 경로에서, 층의 높이와 남은 두께, 도메인의 높이를 알림([두 경로](geometry_document.md)) |
| `I-CIRCLE-SIDES` | 기하 영역에서 메시한 문서에서, `mesh.element_size`가 반지름의 0.74배보다 커서 온전하거나 잘린 원의 변이 가장 적은 16개뿐임. `mesh.element_size` 경로에서 원마다 한 번, 변이 늘기 시작하는 크기와 함께 알림([넘기기](geometry_engine.md#meshine-넘기기)) |
| `I-ACCEPT-UNUSED` | `accept`가 가리키는 경고가 인정되지 않고 남음. 그 경고를 인정하는 자리가 아닌 곳에 적혀 있기 때문: 형상에 적은 `W-PIECE-DROPPED`(메시가 내므로 물리 항목에 적음), 물리 항목에 적은 `W-MAGNITUDE`(값 옆에 적음). 메시지가 적을 자리를 알려 줍니다. 나지 않은 경고의 `accept`와, 다른 값의 경고만 남아 있을 때 값 옆에 적은 `accept`는 알리지 않습니다 |
| `I-CHECKED-AT-RUN` | `simcase validate`에서만, `thermal.phase_change2d` 영역 문서에서: 영역의 등온 녹는점에 고정한 벽, 또는 메시 변을 함께 쓸 수 있는 두 경계 이름(변과 그 위의 selection, 또는 고정 온도 옆의 자연 조건). 벽이 어느 영역에 닿는지, 이름이 어느 변을 갖는지는 메시에서만 알 수 있으므로 `run`이 확인하고 거기서 거부합니다. 종료 코드는 0 그대로입니다([상변화](thermal_phase_change2d.md#재료-영역)) |
| `W-P1-LOCKING` | 1차 셀이 하중에 비해 지나치게 뻣뻣한(굽힘이나 비압축성 근처) 정적 역학 문서(`mechanics.elasticity2d`, `mechanics.thermoelastic2d`, `mechanics.elasticity3d`, `mechanics.thermoelastic3d`, `mechanics.contact2d`, `mechanics.cohesive2d`, `mechanics.hyperelasticity3d`), 또는 `element_order` 1에서 [잠기는](../galerkin/plastic_locking.md#문서에서) 소성 문서(`mechanics.plasticity3d`, `mechanics.finite_strain_plasticity3d`; `physics.<name>.element_order`에). 풀이 뒤 `mesh.element_size`나 `mesh.subdivision_count`에, 추정한 오차와 함께 ([추정과 한계](../galerkin/stress_recovery.md#문서에서)). `element_order` 1인 고유 진동, 조화 응답, 진동 음향, 시간 응답, 좌굴, 압전 문서에서는 `physics.<name>.element_order`에(`connections`가 있거나 물체의 모양에서도 [드러나면](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고) `mesh.element_size`에), 양해법 동역학 문서에서도 냄 ([추정과 한계](../galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때)) 마지막 설계에 비해 요소가 너무 뻣뻣한 위상 최적화에서도 `mesh.element_size`에 냄 ([실행이 알리는 것](mechanics_topology2d.md#실행이-설계에-대해-알리는-것)) |
| `W-MEAN-DILATATION-SOFT` | `element_order` 2인 `mechanics.finite_strain_plasticity3d` 문서에서 평균 팽창 요소가 굽힘에 비해 너무 무름. 대개 두께당 요소가 3개보다 적을 때이고, 풀이 뒤 `physics.<name>.mean_dilatation` 경로에서 냄([표](mechanics_finite_plasticity3d.md#너무-무른-요소의-경고)) |
| `W-LOAD-STEPS` | 하중 계수가 너무 적어 변위나 반력이 5 % 넘게 틀리는 `mechanics.plasticity3d` 경로. 풀이 뒤 `physics.<name>.load_factors`나 `load_cases`에 ([추정과 한계](../galerkin/plastic_steps.md)). `mechanics.finite_strain_plasticity3d`에서는 하중 단계가 커서 그럴 수 있는 경로이고, `load_step_check`를 켜면 그런 경로 ([규칙](mechanics_finite_plasticity3d.md#하중-단계-경고)) |
| `W-SMALL-STRAIN` | 0.3 rad보다 크게 돌거나, 5 %보다 크게 변형되거나, 큰 변형 이론이라면 처짐이 10 %쯤 넘게 달라질 선형 정적·판·쉘·`mechanics.transient3d` 결과, 또는 [자기 검사](frame3d.md#실행이-자기-답에-대해-알리는-것)에서 처짐이나 안정이 틀린 골조. 풀이 뒤 `physics.<name>`에 ([작은 변형률 이론](mechanics_elasticity3d.md#작은-변형률-이론)) |
| `W-FEW-TIME-STEPS` | 한 주기에 시간 단계가 10개보다 적거나 여러 주기에 걸쳐 이력이 밀린 `mechanics.transient3d` 운동. 풀이 뒤 `study.time`에 ([시간 단계가 모자랄 때](../galerkin/structural_transient3d.md#시간-단계가-모자랄-때)) |
| `W-RESONANCE-SKIPPED` | 주파수 5개 이상의 `mechanics.harmonic3d` 훑기에서, 그 사이의 공진이 적힌 모든 진폭보다 10 % 넘게 큼(3–4개이면 `I-RESONANCE-SKIPPED`). 풀이 뒤 `physics.<name>.frequency`에 그 주파수와 진폭을 적음([공진 찾기](mechanics_harmonic3d.md#공진-찾기)) |
| `W-CELLS-ACROSS` | 메시가 통로를 막거나, 마주 보는 점착 벽 사이를 가로지르는 셀이 1.5개보다 적거나, 가장 좁은 단면의 자유 속도 절점이 4개보다 적거나, 앞선 이름이 모든 절점을 가져가 정상 입구가 유체를 들이지 않는 3D 흐름 문서(`flow.stokes3d`, `flow.navier_stokes3d`, `flow.transient_navier_stokes3d`, `thermal.conjugate3d`); 풀이 뒤 `mesh.element_size`에 위치를 적음([3D 흐름](flow3d.md#한계)) |
| `W-CONCENTRATION-LAYER` | 반응이나 흐름이 농도를 바꾸는 층에 비해 요소가 너무 두꺼운 정상 `species.transport2d` 결과. 수지가 닫혀도 농도와 총 반응량이 틀릴 수 있음; `physics.<이름>.species.<화학종>`에서 위치와 요소 크기를 알림([화학종 수송](species_transport2d.md#결과)) |
| `W-CONCENTRATION-RANGE` | 농도가 지정·벌크·초기 농도의 범위를, 그 화학종을 만들거나 쓰는 것이 없는 쪽으로 1 % 넘게 벗어난 `species.transport2d` 결과; `physics.<이름>.species.<화학종>`에서([화학종 수송](species_transport2d.md#결과)) |
| `W-INFLOW-NO-INLET` | 지정 농도도 물질 전달도 없는 화학종이 있는 경계로 속도가 들어오는 `species.transport2d` 문서나 결과; 그 경계의 `prescribed_concentration` 경로에서 화학종을 이름으로 댐([화학종 수송](species_transport2d.md#결과)) |
| `W-RADIATION-THIN`, `W-RADIATION-LAYER`, `W-RADIATION-NEGATIVE`, `W-RADIATION-ENGINE` | `thermal.participating_radiation2d` 풀이에 대한 엔진의 경고: 얇은 매질의 P1, 경계층에 비해 거친 셀, 음의 복사, 그 밖의 것([거부와 경고](participating_radiation2d.md#거부와-경고)) |
| `W-AXISYMMETRIC-FLUX` | 축대칭 `em.magnetostatics2d`, `em.eddy_current_axisymmetric`, `em.transient_eddy2d` 풀이의 메시가 투자율이 큰 재료 옆의 자속을 나타내기에 너무 거칢. `physics.<name>`에서, 인덕턴스와 에너지가 작게 나오는 몫과 요소를 몇 배 줄여야 하는지를 말함([까닭](../galerkin/magnetostatics.md#투자율이-큰-재료-옆의-자속)) |
| `W-MHD-HARTMANN-LAYER`, `W-MHD-SIDE-LAYER`, `W-MHD-TURBULENT`, `W-MHD-WALL`, `W-MHD-ENGINE` | `flow.mhd_duct2d`나 `flow.mhd2d`의 풀이: Hartmann 층이나 측벽층의 칸이 모자라고 푼 속도도 성김(더할 `mesh.controls` 항목 포함), 층류라고 확신할 수 없음, 전도도가 계산에 너무 큰 얇은 벽, 엔진의 그 밖의 경고([액체금속 문서](mhd2d.md#진단)) |
| `W-MHD-END-FIELD`, `W-MHD-SHORT-DUCT`, `W-MHD-FACTORIZATION`, `W-MHD-MEMORY` | `flow.mhd3d` 문서나 풀이: 관로가 끝나는 곳에서 자석의 자기장이 한계값에 이르지 않음, 전류나 유동에 비해 관로가 자석의 끝에서 너무 가까이 끝남, 느린 분해가 답을 냄, 메모리 여러 GB. 윗줄의 코드도 내며 고칠 키는 `grid_refinement`([3D 액체금속 관로](mhd3d.md#진단)) |
| `E-MHD-CRITICAL-HEATING`, `W-MHD-NEAR-CRITICAL`, `W-MHD-OWN-HEAT`, `W-MHD-NOT-DEVELOPED`, `W-MHD-AXIAL-CONDUCTION`, `W-MHD-ENTRY-MESH` | `thermal.mhd_duct2d`의 풀이: 수직 관로의 발달한 유동이 하나로 정해지지 않는 가열(거부)이나 그 절반을 넘는 가열, 가열에 비해 작지 않은 유동 자신의 발열, 발달하지 않은 출구, 작지 않은 관로 방향 열전도, 메시 한 칸보다 얇은 가열층. `flow.mhd_duct2d`의 코드도 냄([액체금속 관로의 열](mhd_duct_heat2d.md#진단)) |
| `W-EHL-FILM-GRID`, `W-EHL-GRID-EDGE`, `W-EHL-STARVED`, `W-EHL-RANGE`, `W-EHL-ROUGHNESS`, `W-EHL-FRICTION`, `W-OIL-EXTRAPOLATED`, `I-EHL-SPIKE` | `mechanics.elastohydrodynamic_contact` 문서: 막이나 격자, 짧은 입구, 해석기의 범위, 거칠기보다 충분히 두껍지 않은 막, 미끄럼이 있을 때의 마찰, 제품 자료의 온도 밖인 기름, 격자가 정한 압력 스파이크([윤활 접촉](elastohydrodynamic_contact.md#진단)) |
| `W-ENCLOSURE-BALANCE` | `enclosure_radiation`이 있는 `thermal.steady3d` 결과에서, 닫혔거나 거의 닫힌 함체가 면끼리 교환하는 열의 3 %를 넘는 열을 주변 온도와 주고받음; `physics.<name>.enclosure_radiation` 경로([면 사이 복사 교환](thermal_enclosure_radiation.md#결과)) |
| `W-BOUNDARY-LAYER-MESH` | 메시가 벽이나 벽이 구동 끝·열린 끝과 만나는 곳의 경계층, 또는 파장을 분해하지 못하는 `acoustics.thermoviscous2d` 문서; `mesh.element_size` 경로, 풀기 전에 가장 높은 주파수로 판정. 또는 푼 뒤 평균 속도나 끝 임피던스가 입력과 1 % 넘게 다른 경계([열점성 음향](acoustics_thermoviscous2d.md#어떤-벽-모델을-쓸까)) |
| `W-WAVELENGTH-MESH` | 요소가 도파관 파에 비해 너무 길어 산란 계수가 0.05 넘게 틀릴 수 있는 `em.driven3d` 문서; 산란 행렬을 푼 뒤, `mesh.element_size` 경로([구동 도파관](em_driven3d.md#메시가-충분히-고운가)); 또는 파장당 칸 수가 모자란 `em.cavity3d` 모드, 풀이 뒤([공진기](cavity3d.md#메시가-충분히-고운가)); 또는 셀이 파동에 비해 큰 `acoustics.pressure3d`, `acoustics.modes3d` 결과([파동과 셀](../galerkin/wave_cells.md)); 또는 메시가 장에 비해 거친 `em.tm0_axisymmetric` 문서([TM0 포트](em_axisymmetric.md#tm0-포트emtm0_axisymmetric)); 또는 하중이나 강제 운동이 요소에 비해 너무 짧은 파를 보내는 `mechanics.explicit_dynamics3d`, 실행 뒤([실행 뒤](mechanics_explicit3d.md#실행-뒤)) |
| `W-SKIN-DEPTH` | 도체의 메시가 표피 깊이에 비해 거친 `em.eddy_current3d`, `em.induction_heating3d`, 정현 구동의 `em.transient_eddy3d` 문서: 손실과 저항이 3 % 넘게 틀릴 수 있음; 풀이 뒤, `mesh.element_size` 경로([3D 와전류](em_magnetic3d.md#도체의-메시가-표피-깊이에-비해-충분히-고운가)). 도체 표면에 표피 깊이마다 요소가 하나보다 적은 `em.eddy_current2d`, `em.eddy_current_axisymmetric`, `em.induction_heating_axisymmetric`, 정현 구동의 `em.transient_eddy2d` 문서도 같음([2D 와전류](em_eddy_current2d.md#결과)) |
| `W-PORT-NEAR` | 포트가 불연속에 너무 가까워 고차 모드가 닿는 `em.driven3d` 문서: 메시가 고와도 산란 계수가 틀릴 수 있음; 풀이 뒤, `physics.<name>.ports` 경로([구동 도파관](em_driven3d.md#포트가-유전체에서-충분히-먼가)); 또는 TEM 위의 모드가 포트에 닿는 `em.tm0_axisymmetric` 문서([TM0 포트](em_axisymmetric.md#tm0-포트emtm0_axisymmetric)) |
| `W-LAYER-RETURN` | 정합층이 파의 일부를 돌려보내는 `em.driven3d` 문서: 더 센 층으로 풀면 산란 계수가 0.02 넘게 바뀝니다. 풀이 뒤 `physics.<name>.pml.pml_thickness`에 냅니다([정합층](em_driven3d.md#정합층-도파관이-이어지거나-공간으로-열릴-때)) |
| `W-EDGE-ORDER` | `element_order`가 1이고 도파관 안에 날카로운 금속 모서리가 있는 `em.driven3d` 문서: 그곳에서 장이 끝없이 커지며, 확인한 사례에서 0.14까지 틀림; 풀이 뒤, `physics.<name>.element_order` 경로. `element_order` 2를 쓰십시오 |
| `I-MESH-CONDUCTOR-EDGES` | 정보: `em.driven3d` 문서의 메시를 도파관 안에 있는 금속의 날카로운 모서리에서 잘게 함; `mesh.conductor_edge_size` 경로 |
| `W-MOVING-AXIAL-FIELD` | 균일한 외부 자기장에 회전하는 몸의 축 방향 성분이 있는 `em.moving_conductor3d` 문서: 메시가 만든 손실이 몸의 나머지 손실의 5 %를 넘음; 풀이 뒤, `physics.<name>.motion.<entry>` 경로([움직이는 도체](em_moving_conductor3d.md#한계)) |
| `W-CONTACT-LARGE-SLIDING` | 작은 미끄럼의 `mechanics.contact2d` 결과에서 접촉 절점이 상대 모서리 길이보다 멀리 표면을 따라 움직임, `physics.<name>.contact.<pair>` 경로([접촉](mechanics_contact2d.md)) |
| `W-CONTACT-COARSE`, `W-CONTACT-PRESSURE` | 접촉 자리에 요소가 모자라 힘과 압력이, 또는 최대 압력만 틀릴 수 있는 `mechanics.contact2d`나 `mechanics.contact3d` 결과. 풀이 뒤 그 접촉 쌍에 ([접촉 영역의 요소 수](mechanics_contact3d.md#접촉-영역의-요소-수)) |
| `W-PLATE-THICK` | 잡은 변을 가로지르는 길이의 절반보다 두꺼워 판 이론이 맞지 않는 `mechanics.plate2d` 판. 두께나 직사각형의 단위를 잘못 적은 때가 많음 ([선반](mechanics_shell.md#선반-받침이-답을-정합니다)) |
| `W-PLATE-MESH` | 메시가 거칠거나 칸이 길어, 어림으로 처짐이나 모멘트가 3 % 넘게 틀린 판 문서, 또는 평면 위의 셸 문서. 풀이 뒤에 ([판](mechanics_shell.md#판-실행할-때마다-추정)) |
| `W-SHELL-MESH` | 굽은 셸 문서(정적, 진동수, 좌굴)의 칸이 길어(대개 둘레 방향), 더 고운 격자에서 가장 큰 변위나 진동수, 가장 낮은 하중 배율이 5 % 넘게 달라짐. 더 고운 격자가 너무 커 풀 수 없으면 칸의 길이만 보고 말함. 풀이 뒤에 ([굽은 셸](mechanics_shell.md#굽은-셸-칸이-길면-한-번-더-풉니다)) |
| `W-SHELL-THICK` | 두께가 반지름의 0.1을 넘는 원통이나 구에 압력을 건 정적·좌굴 문서: 하중이 가운데 면에 걸리고, 응력이 낮게 나옴 ([두꺼운 셸](mechanics_shell.md#두껍고-굽은-셸의-압력)) |
| `W-POINT-STRESS` | 가장 큰 응력이 점하중 자리에 있거나 칸을 두 번 반으로 줄이면 그 자리가 되는 정적 판이나 셸: 메시를 줄일수록 커짐 ([점하중](mechanics_shell.md#점하중-아래의-응력)) |
| `W-LAYER-SHEAR` | 층의 전단 강성이 기본 `shear_correction_factor`와 달라서, 또는 심이 너무 물러 판 이론 자체가 맞지 않아서 처짐, 진동수, 하중 배율이 5 % 넘게 틀린 겹판이나 셸. 풀이 뒤에 ([층](mechanics_laminate.md#무른-심-층의-전단-강성)) |
| `W-FACE-WRINKLING` | 단단한 겉판이 무른 심 위에서 판 이론의 좌굴 하중보다 낮은 데서, 또는 정적 문서의 하중 가까이에서 저 혼자 좌굴하는 겹판이나 셸. 풀이 뒤에 ([겉판의 주름](mechanics_laminate.md#겉판의-주름)) |
| `W-CRACK-GRID` | 균열 끝의 응력 확대 계수를 구하기에 격자가 성긴 `mechanics.elasticity2d`의 가장자리 균열. 풀이 뒤 `mesh.subdivision_count`에 ([균열에 비해 성긴 격자](mechanics2d.md#균열에-비해-성긴-격자)) |
| `W-CLOSE-MODES`, `W-RIGID-MODES` | 고유 진동수가 서로 가깝거나(SRSS), 모드가 스펙트럼의 강체 구간에 있어 함께 최댓값에 이르는데 조합은 서로 무관하다고 본 응답 스펙트럼 결과 ([응답 스펙트럼](mechanics_response_spectrum3d.md#결과)) |
| `W-FATIGUE-SIGN` | 등가 응력이 응력의 부호 바뀜을 놓쳐 수명이 훨씬 길게 나올 수 있는 피로 수명 ([피로](fatigue_life.md#결과)) |
| `W-CURRENT-STEP` | 전류가 한 시간 단계 안에 켜지거나 뛰는 `em.transient_eddy2d`나 `em.transient_eddy3d` 문서. 그 단계의 전압과 장이 시간 간격에 달림 ([2D](em_transient_eddy2d.md#결과), [3D](em_transient_eddy3d.md#포화-철심)) |
| `I-VERY-HOT` | 고체의 열 해석(`thermal.*`, `joule.*`, `thermoelectric.*`, `em.induction_heating*`, 열탄성)에서 어느 시각이든 가장 높은 온도가 4000 K를 넘음. 고체로 남는 물질이 거의 없는 온도이므로, 전압이나 발열의 크기나 단위가 틀렸을 수 있음. `physics.<name>`에 그 온도와 그 항목에 적힌 열의 원천을 함께 알림. 문서가 준 온도가 이미 4000 K를 넘거나 유체가 있는 종류(`thermal.buoyant2d`, `thermal.conjugate2d` 등)이면 알리지 않음. [다중물리 문서](multiphysics_document.md)에서도 알리지 않으므로 온도를 직접 확인할 것. 안내이므로 `--strict`는 멈추지 않음 |
| `I-CRACK-RUN` | 두 하중계수 사이에서 자란 상장 균열. 반력의 최대가 그 사이에 있고 저장된 최대보다 클 수 있음. 두 계수와 상한을 적음 ([두 계수 사이](mechanics_phase_field_fracture2d.md#두-하중계수-사이에서-달리는-균열)) |
| `I-CORNER-MAXIMA` | 서로 다른 주어진 속도가 모서리에서 만나는 유동. 그곳의 최대 압력과 벽 전단 응력은 메시를 줄일수록 커짐 ([유동 결과](flow2d.md#결과)) |
| `W-ENGINE` | 모든 실행: 해석기나 그 아래 라이브러리가 따로 코드가 없는 Python 경고를 냄. 메시지는 경고의 클래스로 시작함 |
| `W-ROTOR-STEP` | 회전자가 미끄럼 원에서 고르지 않은 걸음으로 도는 전기 기계. 유도 전압과 전류가 틀릴 수 있음. 속력 하나와 고른 시간을 쓰는 이 릴리스의 문서에서는 나오지 않음([회전기](em_rotating_machine2d.md)) |
| `W-LENGTH-SCALE` | `length_scale`이 물체의 10배를 넘는 `mechanics.phase_field_fracture2d` 문서. 단위를 잘못 쓴 경우 등([파괴](mechanics_phase_field_fracture2d.md)) |
| `W-MODE-WINDOW` | 상자가 작은 `em.modes2d` 실행. `geometry` 경로에서는 벽이 모드의 굴절률을 바꾸고, `physics.<name>.mode_count` 경로에서는 요청보다 적은 모드를 찾았는데 벽이 하나를 클래딩 굴절률 아래로 밀었을 수 있음([창과 메시](waveguide_tutorial.md#실행이-셈하는-것)) |
| `W-STATIC-MODES` | 파장이 상자의 차단 파장에 있는 `em.modes2d` 실행. 정적 해가 모드에 섞일 수 있음 |
| `W-THIN-FILM` | 막 모델이나 메시의 한계를 벗어난 `flow.thin_film2d` 결과. 메시지는 `film_warnings`의 코드로 시작함([얇은 막](thin_film2d.md)) |
| `W-BOUNDARY-LAYER-RANGE` | `"wall_model": "boundary_layer"`인 `acoustics.thermoviscous2d` 문서에서 벽 사이나 벽의 곡률 반지름이 경계층 10개보다 작음; `physics.<name>.wall_model` 경로([열점성 음향](acoustics_thermoviscous2d.md#어떤-벽-모델을-쓸까)) |
| `W-SOLID-WAVELENGTH-MESH`, `W-FLUID-WAVELENGTH-MESH`, `W-NARROW-GAP-MESH`, `W-WET-SURFACE-MESH`, `W-RESPONSE-MESH`, `W-SLOW-COUPLING`, `W-POINT-NEAR-SURFACE`, `W-EXTERIOR-ACOUSTICS` | `mechanics.vibroacoustic_exterior3d` 문서의 풀이기가 낸 경고를 그 문장 그대로, 풀이 뒤에 냄([언제와 위치](mechanics_vibroacoustic_exterior3d.md#경고)) |
| `W-SECTOR-ODD-CELLS` | 섹터나 두 섹터 사이의 틈이 홀수 칸에 걸쳐 대칭인 기계에도 가짜 토크가 생기는 `em.rotating_machine2d`나 `em.rotating_machine_static2d` 문서. 그 층의 `sectors` 경로에서 섹터 이름과 두 배로 한 `angular_divisions`를 알림([칸의 대각선](em_rotating_machine2d.md#칸의-대각선)) |
| `W-TORQUE-MESH` | 가장 큰 토크가 같은 메시의 2차 요소가 내는 값과 2 % 넘게 다른 `em.rotating_machine2d`나 `em.rotating_machine_static2d` 실행. `geometry.machine.angular_divisions` 경로에서 쓸 분할 수를 알림([토크와 메시](em_rotating_machine2d.md#토크를-내기에-거친-메시)) |
| `W-TRANSMISSION-END` | `transmission.to` 경계의 임피던스가 기체의 ρc와 1 % 넘게 달라 그 끝이 반사하고 투과 손실이 보통의 값이 아닌 `acoustics.thermoviscous2d` 문서, `physics.<name>.transmission.to` 경로; 또는 파워 투과 계수가 1보다 큰 문서, `physics.<name>.transmission` 경로; 또는 `from`이나 `to`의 소리가 평면파가 아니거나 아닐 수 있는 문서, `physics.<name>.transmission.from`이나 `.to` 경로([열점성 음향](acoustics_thermoviscous2d.md#결과)) |
| `E-INFLOW-DIRECTION`, `E-INFLOW-SUBSONIC`, `E-EXTRAPOLATED-INFLOW` | 아음속 유입 방향이 어떤 모서리에서 영역 안을 향하지 않거나, 초음속 유입 상태가 아음속이거나(메시지가 그 전압과 전온도를 알림), 초기 상태가 수직 마하수 1 이상으로 초음속 유출에 들어오는 `flow.compressible2d` 문서; 첫 걸음 전에 조건의 경로에서 거부([압축성 유동](compressible_flow2d.md#유입유출-조건의-오용)) |
| `W-INFLOW-SUBSONIC-EDGES`, `W-EXTRAPOLATED-INFLOW`, `W-OUTFLOW-PRESSURE-IGNORED`, `W-OUTFLOW-BACKFLOW`, `W-OUTFLOW-SHOCK-HELD`, `W-INFLOW-CLIPPED` | 유입·유출 조건을 잘못 쓴 `flow.compressible2d` 문서나 결과: 문서가 증명하는 곳은 검증에서 초기 상태로, 실행에서는 경계 태그별 엔진의 오용 계수로; 조건의 경로([압축성 유동](compressible_flow2d.md#유입유출-조건의-오용)) |
| `W-LOW-MACH`, `W-SHORT-END-TIME`, `W-NOT-STEADY`, `W-WEAK-SHOCK-LIMITER` | 가장 큰 유입 마하수가 0.2 미만이거나(또는 실행이 엔진의 저마하 경고로 끝남), 단일 연구가 영역을 한 번 지나는 시간보다 짧거나 끝에서 아직 변하거나, 기본 제한자에 압력비 1.3 미만의 도약이 있는 `flow.compressible2d` 문서([압축성 유동](compressible_flow2d.md#유입유출-조건의-오용)) |
| `W-POROUS-RANGE` | 다공성 흡음재가 적힌 주파수에서 모델의 범위 밖이거나 점성 길이가 열 길이보다 긴 `acoustics.pressure3d`·`acoustics.thermoviscous2d` 문서; `physics.<name>.porous_regions.<region>` 경로([다공성 흡음재](acoustics_porous_regions.md#경고와-거절)) |
| `W-POROUS-MESH` | 같은 문서에서 가장 높은 주파수일 때 다공성 영역의 가장 긴 변이 재료 안의 파동에 비해 너무 김; `mesh.element_size` 경로 |
| `W-POROUS-FRAME` | 같은 문서에서 `outward_normal_velocity`가 다공성 영역의 면을 구동하거나, `acoustic_screens`의 스크린이 그 위에서 질량으로 작용함. 진동하는 벽 위의 골격은 함께 움직이지만 모델은 이를 다루지 않음; `physics.<name>.porous_regions.<region>` 경로([골격이 중요할 때](../galerkin/porous_acoustics.md#골격이-중요할-때)) |
| `W-ABSORPTION-PLANE-WAVE` | `absorption`이 있는 같은 문서에서 그 경계의 소리가 평면파가 아니거나(계수를 주지 않음) 주파수가 첫 차단 주파수보다 높음; `physics.<name>.absorption` 경로([결과](acoustics_porous_regions.md#결과)) |
| `W-BAND-RESOLUTION` | [1/3 옥타브 대역](acoustic_bands.md)을 쓴 같은 문서에서, 푼 주파수 사이의 공진이 대역 값을 틀리게 만들거나 이를 판단하지 못했을 때. 위치는 `physics.<name>.frequency` |
| `W-PERFORATED-PLATE-RANGE` | 타공판이 모델의 범위 밖인 `acoustics.thermoviscous2d`나 `acoustics.pressure3d` 문서; `physics.<name>.perforated_plates.<plate>` 경로([타공판](acoustics_perforated_plates.md#경고와-거부)) |
| `W-PERFORATED-PLATE-RIM` | 타공판이나 스크린이 기체 안에서 끝나는 `acoustics.pressure3d` 문서, 메시를 만든 뒤. 선형 요소가 그 자리에서 부정확함; 같은 경로([3차원](acoustics_perforated_plates.md#3차원)) |
| `W-PERFORATED-PLATE-LEVEL` | 같은 문서에서, 풀이 뒤에, 구멍 안의 기체가 빨라 제트가 판의 저항을 10 % 넘게 늘린다고 추정될 때([큰 소리](acoustics_perforated_plates.md#큰-소리)) |
| `W-POTENTIAL-JUMP` | 전위가 다른 두 도체가 틈 없이 맞닿은 `em.transient_electroquasistatic2d`, `em.electroquasistatic2d`, `em.transient_electroquasistatic3d`, `em.electroquasistatic3d` 결과. 모서리 가까이의 전하나 전류가 요소를 줄일수록 끝없이 커지므로 메시의 값입니다. `admittance_matrix`에서는 적은 전위와 상관없이([준정전](em_electroquasistatic2d.md#경고)) |
| `W-CHARGE-REVERSAL`, `W-QUASISTATIC` | 걸음이 너무 길어 이완하는 전하의 부호를 풀이가 뒤집은 `em.transient_electroquasistatic2d`(또는 `3d`) 결과, `study.time`에서. 빠진 유도나 파동 전파가 영향을 주는 주파수와 크기의 `em.electroquasistatic2d`(또는 `3d`) 결과, `physics.<이름>.frequency`에서([준정전](em_electroquasistatic2d.md#경고)) |
| `W-POTENTIAL-JUMP` | 전위가 다른 두 경계가 틈 없이 맞닿은 `em.electrostatics2d`, `em.electrostatics3d`, `electrochemistry.secondary2d`, `electrochemistry.tertiary2d` 결과. 모서리의 전하나 전류가 요소를 줄일수록 끝없이 커지므로 메시의 값임. `em.charged_particles3d`에서는 전기장이 그렇고, 가장 큰 전기장과 모서리 가까이 지나는 궤적이 메시의 값임. 적은 전위와 상관없이 도체를 1 V 차이로 두는 `capacitance_matrix`에도 붙음([정전기](em_electrostatics2d.md#공유-절점-prescribed_electric_potential의-순서가-정함)) |
| `W-CONCENTRATION-JUMP` | 두 경계가 한 화학종을 다른 농도로 고정하고 틈 없이 맞닿은 `species.transport2d`나 `electrochemistry.tertiary2d` 결과. 각 경계의 확산 유입이 요소를 줄일수록 끝없이 커지므로 메시의 값임. 둘의 합은 영향을 받지 않음([화학종 수송](species_transport2d.md#결과)) |
| `W-PRESCRIBED-INFLOW` | 입구의 이류 유입이 `prescribed_concentration`의 유입과, 가장 큰 지정 유입의 1 %보다 많이 다른 `species.transport2d` 결과. 농도가 다른 입구와 모서리에서 만나며, 한 절점은 두 값을 가질 수 없음. 답은 돌려주고, 차이는 요소 크기와 함께 줄어듦([화학종 수송](species_transport2d.md#결과)) |
| `W-SKIN-DEPTH` | 도체 표면의 셀이 표피 깊이의 절반보다 높은 `em.eddy_current3d`, `em.induction_heating3d`, 사인으로 구동하는 `em.transient_eddy3d` 결과; 풀이 뒤 `mesh.element_size`에([표피 깊이](../galerkin/wave_cells.md#표피-깊이)); 또는 도체 표면에서 표피 깊이 하나에 요소가 하나보다 적은 `em.eddy_current2d`, `em.induction_heating_axisymmetric` 결과([세는 방법](em_eddy_current2d.md#결과)) |
| `W-CONDUCTOR-LOSS-MESH` | 판을 따르는 자기장 속의 얇은 판처럼 셀 때문에 도체의 손실이 5 % 넘게 크다고 추정되는 `em.eddy_current3d`, `em.induction_heating3d` 결과; 풀이 뒤 `mesh.element_size`에([얇은 판](../galerkin/wave_cells.md#thin-sheets)) |
| `W-ABSORBING-GUIDE` | 도파관의 끝에 흡수면이 있어 모드의 일부를 반사하는 `em.driven3d` 결과; 풀이 뒤 `physics.<name>.absorbing`에([흡수면](../galerkin/wave_cells.md#도파관-끝의-흡수면)); [파를 돌려보내는 임피던스 ρc의 끝](../galerkin/wave_cells.md#덕트-끝의-임피던스-ρc)이 있는 `acoustics.pressure3d` 결과는 `physics.<name>.specific_acoustic_impedance`에 |
| `W-METAL-START` | 금속이 있는 몸체에 첫 시각부터 전압을 건 준정전 시간 실행: 금속의 전하가 움직이기 전이라 그때의 손실과 전도 전류는 뜻이 없음 |
| `W-CHARGE-TIME-STEP`, `W-FIELD-RESOLUTION` | 시간 걸음(반으로 나눠 다시 풀어 판단) 때문에 전하나 전류가 약 3 %보다 많이, 또는 메시(요소 사이 전기장의 변화로 판단) 때문에 전하, 전류, 손실, 어드미턴스가 약 2 %보다 많이 틀린 준정전 결과([준정전](em_electroquasistatic2d.md#경고)). `em.electrostatics3d`에서는 메시만 보며, 전하, 정전 용량, 저장 에너지를 판단함([3D 정전기](em_electrostatics3d.md#경고-거친-메시)). `em.electrostatics2d`와 `em.magnetostatics2d`도 메시만 보며, 전하나 자속 쇄교, 그리고 에너지를 판단함([2D 정전기](em_electrostatics2d.md#경고-거친-메시), [2D 정자기](em_magnetostatics2d.md#경고-거친-메시)) |
| `W-CHARGE-NOT-JUDGED` | `capacitance_matrix` 없이 `"solver": "amg-pcg"`로 푼 `em.electrostatics3d`: 이름을 댄 도체의 전하에 메시가 충분한지 판단하지 않음([3D 정전기](em_electrostatics3d.md#경고-거친-메시)) |

`W-WIEDEMANN-FRANZ`와 `W-SOUND-SPEED`는 나오지 않습니다. 둘 다 `W-MATERIAL-PAIR`가 봅니다.
아직 검사하지 않는 것: `W-TIME-SCALE`,
`W-STRAIN-LARGE`, `W-DATUM-FAR`, `W-LIBRARY-RATIO`, `W-TEMPERATURE-RANGE`,
`W-EFFECTIVE-INDEX-RANGE`, `W-ANISOTROPY-MISSING`,
`I-VERTEX-SNAPPED`, `E-SCALE-MISMATCH`. 직사각형 문서에는 태그된 길이가 없으므로 잘못 밝힌
직사각형은 extent 줄과 밀리미터를 미터로 쓴 유형으로만 드러납니다.

### 목록에서 K로 쓴 섭씨 값

공용 `W-CELSIUS-AS-KELVIN`은 단일 값뿐 아니라 판독기가 변환하는 온도 목록도 읽습니다. 태그 배열
(`{"unit": "K", "values": [...]}`), 양 문자열의 짧은 목록, `valid.temperature` 범위 `[lo, hi]`입니다. 슬롯 표에서
절대 온도 목록을 받는 슬롯은 열 개입니다. `thermal_conductivity`, `electrical_conductivity`,
`seebeck_coefficient` 표의 온도 축(`materials.<m>.<property>.temperature`), `linear_resistivity` 전도도의
`valid.temperature` 범위(`materials`와 `joule.temperature2d` 항목), 윤활유 `data_sheet`의 두 `temperature` 값
(`mechanics.elastohydrodynamic_contact`, 축으로 검사), 그리고 `thermal.transient2d`,
`thermal.transient_buoyant2d`, `thermal.phase_change2d`, `thermal.phase_change3d`의
`prescribed_temperature.<boundary>`입니다.

- 고정 온도 목록의 모든 원소는 어떤 단위로 썼든 "250 K 이상인 다른 온도"로 셉니다. 표의 온도 축이나 `valid` 범위는
  모든 점이 150 K 이상일 때만 셉니다. 4 K에서 300 K까지의 구리 표는 77 K 벽이 실수라는 근거가 아니므로 그 옆의
  극저온 문서는 조용하고, 250~500 K 표 옆의 25 K 벽은 여전히 경고합니다.
- 고정 온도 목록은 K나 mK로 쓴 원소 하나라도 150 K 미만이면 경고합니다. 300 K 주위 온도 옆의 벽 목록
  `{"unit": "K", "values": [295, 70, 70]}`은 경고합니다.
- 표의 온도 축과 `valid` 범위는 모든 점이 150 K 미만일 때만 경고합니다. 4 K나 77 K에서 시작해 상온까지 가는
  극저온 표는 300 K 벽 옆에서도 조용하고, K로 쓴 °C 축 20~120은 잡힙니다.
- 목록 경로마다 경고는 하나입니다. 150 K 미만인 원소를 자리와 값으로(`values[1] = 70 K`) 밝히고, 목록을 °C로
  쓴 것을 제안합니다. 태그 배열은 `unit`이 `degC`가 되고, 짧은 목록이나 범위는 K나 mK로 쓴 원소마다 숫자를
  그대로 두고 `degC`를 붙입니다.
- 목록의 값 객체에 둔 `accept`로 인정합니다:
  `{"value": {"unit": "K", "values": [...]}, "accept": {"W-CELSIUS-AS-KELVIN": "<이유>"}}`. 물리 항목의
  `accept`는 다른 값 경고처럼 이 경고를 인정하지 않습니다(`I-ACCEPT-UNUSED`). `--strict`에서는 열린 경고가 있으면
  종료 코드가 3입니다.
- `thermal.phase_change2d`나 `thermal.phase_change3d` 문서에서는 종류 자신의 규칙([범위 경고](thermal_phase_change2d.md#범위-경고))이
  고정 온도 목록에 먼저 경고하고, 이 규칙은 그 경로에 경고를 더하지 않으므로 경로마다 경고가 하나입니다.
- 표의 축이나 `valid` 범위 밖의 문서 온도를 거부하는 종류(`E-OUTSIDE-VALID`, 예를 들어 `thermoelectric.steady3d`와
  `joule.temperature2d`)는 300 K 온도 옆에 K로 쓴 °C 축을 거부합니다. 경고는 그 거부 옆에 함께 나와 이유를 밝힙니다.

조용한 경우:

- 모든 원소가 150 K 이상인 목록. 예를 들어 °C로 뜻했지만 K로 쓴 160~400;
- 어디서든 150 K 이상에 닿는 표의 축. 예를 들어 K로 쓴 °C 축 20~200;
- °C나 °F로 쓴 목록: K로 쓴 것이 아니라 변환됩니다;
- 250 K 이상인 다른 온도가 없는 문서의 목록(상변화 종류는 제외. 그 종류의 규칙은 다른 온도와 상관없이 150 K
  미만에서 경고합니다).

150 K와 250 K는 단일 값의 수치 그대로입니다. 종류가 슬롯 표 밖에서 읽는 온도와 매개변수 훑기의 `study.values`는
목록으로 검사하지 않습니다.

저장소의 문서는 이 규칙이 목록을 읽기 전에도 후에도 `W-CELSIUS-AS-KELVIN`을 내지 않습니다. 654개 문서입니다.
`examples/`와 `tests/` 아래의 JSON(고정 자료 안의 문서 포함), 예제 목록과 모든 `*_examples.py` 모듈, Studio 예제,
그리고 physmat의 온도 표와 열·기계 기록마다 그것을 읽는 종류의 문서를 300 K 경계 온도 옆에 두었고, 각 표의 온도
점은 k(T) 축으로도 직접 썼습니다. 열·기계 기록 `tin`, `silicon_carbide`, `fr4_in_plane`, `underfill_generic`
넷은 열전도도가 없어 온도를 읽는 어떤 종류도 이름으로 부르지 못하며, 넷 모두 온도 축이 없습니다.

C1 (g), 세 극저온 표: 규칙은 표의 온도 축만 읽으므로, 시험은 구리(4~300 K), 규소(77~400 K), 텔루르화 비스무트(100~400 K)의
실제 온도 범위를 지어낸 물성값과 함께 쓰고 그렇다고 밝힙니다. 시험을 쓰기 전에 등록을 이렇게 고쳤습니다. 세 표는 300 K
경계 온도 옆에서 경고하지 않습니다.

### 함께 있을 수 없는 물성

`W-MAGNITUDE`는 값을 하나씩 봅니다. 그 범위는 공기와 강철, 고무와 다이아몬드를 다 받아야 하므로 밀도 7.85 kg/m³과 영률 200 MPa가 지나갑니다.
재료의 나머지 값과 함께 보면 보통은 있을 수 없는 값입니다. `W-MATERIAL-PAIR`는 균질한 보통 재료에서 범위가 좁은 조합을 봅니다.

| 조합 | 볼 때 | 균질한 보통 재료 |
|---|---|---|
| √(E/ρ) | 모든 고체; ρ > 4500 kg/m³ | 5–25,000 m/s; ≥ 700 m/s |
| E와 k | k ≥ 50 W/(m K) | ≥ 0.5 GPa |
| E·α | 모두 | ≤ 10 MPa/K |
| α와 k | k ≥ 8 W/(m K), 등방성 | ≥ 2e-7 1/K |
| 항복 응력/E | 모두, 위쪽 한계는 E = 0.1 GPa부터 | 3e-6–0.3 |
| k/(ρc) | 모두 | 1e-8–3e-3 m²/s |
| ρc | k ≥ 2 W/(m K); ρ ≥ 500 kg/m³ | ≥ 3e4; ≥ 4e5 J/(m³ K) |
| ρ와 k | k ≥ 2 W/(m K) | ≥ 30 kg/m³ |
| 점성 | ρ < 100; 100–600; ≥ 600 kg/m³ | 3e-6–3e-4; ≥ 2e-6; ≥ 3e-5 Pa s |
| 프란틀 수 | ρ < 100 kg/m³; 그 밖 | 0.1–5; ≥ 0.002 |
| 음속 | 모두; ρ ≥ 900 kg/m³ | 50–12,000; ≥ 400 m/s |
| ρ × 음속² | ρ < 50 kg/m³ | 100 Pa–100 MPa |
| k/σ | σ ≥ 1e5 S/m, 위쪽 한계는 1e6부터 | 5e-7–2e-3 V²/K |
| S²σ/k | 모두 | ≤ 0.01 1/K |
| σ 옆의 ρ, E | σ ≥ 2e6 S/m | ≥ 200 kg/m³, ≥ 0.5 GPa |

E는 `youngs_modulus`(또는 `elasticity_tensor`의 가장 큰 값), ρ는 `mass_density`, k는 `thermal_conductivity`, c는 `specific_heat_capacity`
(ρc는 `volumetric_heat_capacity`도), α는 `linear_expansion_coefficient`, σ는 `electrical_conductivity`, S는 `seebeck_coefficient`입니다.

```text
with youngs_modulus 2e+11 Pa and mass_density 7.85 kg/m^3, the speed of sound in this solid is 159600 m/s; ordinary uniform
materials have 5 to 25000 m/s. Is mass_density 7850 kg/m^3 or youngs_modulus 2e+08 Pa meant?
```

문장은 값 하나를 1000배나 100만 배 키우거나 줄여서 모든 조합이 맞게 되는 후보를 모두 적습니다. 일부러 만든 재료라면 조합의 어느 값에나 적어
받아들입니다: `{"value": "7.85 kg/m^3", "accept": {"W-MATERIAL-PAIR": "<이유>"}}`.

**`accept`를 쓸 곳.** 여러 재료를 하나로 뭉뚱그린 것이나 보통 물질이 아닌 것은 값이 맞아도 알릴 수 있습니다. 그때는 문장이 권하는 값이 틀린 것이니,
적은 값을 그대로 두고 그 옆에 까닭을 적으십시오. 검토에서 일부러 까다로운 것만 모은 재료 106개 가운데 24개에 떴습니다. 그 가운데 몇입니다.

| 재료 | 걸린 조합 |
|---|---|
| 하나의 재료로 본 권선: σ는 선 방향, k는 가로 방향(3e7 S/m, 0.8 W/(m K)) | k/σ |
| 텅스텐이나 납 가루를 채운 고분자 차폐재 | 무거운 고체의 √(E/ρ) |
| 탄소섬유가 든 무른 방열 패드(k 50–100 W/(m K), E 1.5–20 MPa) | E와 k |
| 열팽창이 없게 만든 탄소 복합재 | α와 k |
| 금속 폼, 늘어나는 도체 | σ 옆의 E |
| 아크 플라스마, 2000 K의 수소 | k/(ρc), ρ와 k |
| 거품, 기포가 섞인 물 | 점성, 음속 |
| 온도를 적지 않는 유동 문서의 약 15 K 아래 헬륨, 약 60 K 아래 수소 증기 | 점성 |

보지 못하는 것:

- **물성이 하나뿐이거나 E와 푸아송 비만 있는 재료.** 견줄 짝이 없습니다.
- **다른 실제 재료처럼 보이는 실수.** 점성이 1 Pa s인 물은 기름일 수 있습니다. 10배 실수는 찾지 않습니다.
- **무차원 유동.** 밀도가 정확히 1이면 점성을 보지 않습니다.
- **아주 찬 부품.** 비열이 0으로 가므로, 100 K보다 낮은 온도가 있는 문서에서는 c가 든 조합, k/σ, 가벼운 유체의 점성을 보지 않습니다.
- 온도 표는 전체가 범위 밖일 때만 알립니다. 조합의 값 하나에 이미 `W-MAGNITUDE`가 있으면 알리지 않습니다.

1000배 실수 가운데 대부분 조용한 것과, 아래 461종에서 조용한 수:

| 실수 | 조용함 | 까닭 |
|---|---|---|
| 도전율을 작게 | 135개 중 135 | 반도체나 절연체일 수 있음 |
| 액체의 점성을 크게 | 125개 중 125 | 시럽이나 녹은 재료일 수 있음 |
| 제베크 계수를 작게 | 10개 중 10 | 금속이 그런 값을 가짐 |
| 액체의 열전도율을 크게 | 96개 중 79 | 액체 금속일 수 있음 |
| 항복 응력을 작게 | 142개 중 77 | 아주 무른 순금속이 그런 값을 가짐 |
| 고체의 열전도율을 크게 | 242개 중 102 | 열을 못 전하는 재료가 금속처럼 됨 |
| 선팽창 계수를 작게 | 201개 중 87 | 0에 가까운 유리가 있어, 열을 잘 전하는 재료에서만 알림 |
| 영률을 작게 | 233개 중 75 | 유리, 돌, 세라믹이 고무처럼 됨. 무겁거나 열을 잘 전하거나, 항복 응력과 맞지 않을 때 알림 |

얼마나 맞는가(2026-12-24, 띠와 기준은 코드보다 먼저 등록, 재료마다 검사 함수에 바로 넣음):

| 기준 | 문턱 | 첫 목록 294종 | 한 번 고친 뒤 새 목록 461종 |
|---|---|---|---|
| 실제 재료에 필요 없이 알림 | 1 % 이하 | 9종, **3.1 %, 미충족** | 3종, 0.65 % |
| 밀도를 1000배 작게 적음, 전에는 조용 | 80 % 이상 알림 | 87.8 % | 85.5 % |
| 영률을 1000배 작게 적음, 전에는 조용 | 60 % 이상 | 82.3 % | 64.8 % |
| 아무 물성이나 1000배 크거나 작게 적음, 전에는 조용 | 50 % 이상 | 62.3 % | 61.4 % |
| 권한 값 가운데 옳은 값이 있음 | 95 % 이상 | 99.3 % | 99.4 % |

새 목록의 실수 4,270개 가운데 46 %는 전에도 `W-MAGNITUDE`가 알렸고, 33 %를 이제 알리며, 21 %는 조용합니다. 고친 것은 고무의 강도, 아주 가벼운 고체,
케블라입니다. 남은 셋은 4 K의 강철, 밀도 8 %인 구리 폼, 진공 속 달의 흙입니다. 두 목록은 띠를 모르는 작성자가 기억으로 적었고, 출처가 있는 표를
옮긴 것이 아닙니다. 예제 문서 544개와 physmat의 재료에는 뜨지 않습니다.

## 진단

경고가 처음이라면 [실행에 경고가 나왔을 때](../../guide/warnings.md)에서 모든 코드와 할 일을 찾을 수 있습니다.

문서의 진단은 덧붙이기만 하는 목록 하나(`doc.diagnostics`)입니다. 어떤 단계도 다른 단계의
항목을 지우거나 바꾸지 않으며, 문서를 다시 검증하면 새 항목만 덧붙습니다. 문서를 다시 실행하면(`result.doc`도 같습니다)
현재 데이터로 새 목록을 시작하는 사본에서 실행합니다. 메시가 너무 거칠다는 것 같은 지난 실행의 진단은 더 맞지 않으면 새 결과에 남지 않고, 앞선 결과는 자기 진단을 지킵니다. 코드는 physmat의 닫힌 목록입니다.
**fix**는 모든 SI 값을 지키며 묻지 않고 적용해도 됩니다(`"25K"` → `"25 K"`, `"12 ppm/degC"` →
`"12 ppm/K"`, 개수의 `2.0` → `2`, 문자 별칭 `"1 µm"` → `"1 um"`). **suggestion**은 뜻을 바꿀 수
있어(`"10 mPa"` → `"10 MPa"`) 사람만 적용합니다.

심각도: 오류는 문서를 거부하고, 경고는 출력하며, 정보는 나열합니다. 명령줄의 종료 코드는 **0**
유효(실행도 성공), **1** 실행 실패, **2** 문서 오류(읽을 수 없는 JSON과 없는 파일 포함), **3**
`--strict` 때문에만 거부(확인하지 않은 경고나 `I-DATUM-ASSUMED`)입니다.

`run --strict`는 모든 물리 종류와 다중물리 문서에서 두 번 확인합니다.

- **해석 전.** 문서에 인정하지 않은 경고가 있으면 아무것도 실행하지 않고 아무것도 쓰지 않습니다.
- **실행 후.** 메시 생성, 해석, 결과 확인에서 아무도 인정하지 않은 경고가 새로 나면 결과를 쓰고 종료 코드 3을
  냅니다. 메시지에 코드가 나옵니다.

`--strict`가 없으면 그런 실행은 0으로 끝납니다. 어느 쪽이든 경고는 `summary.json`의 `diagnostics`에 있고,
`--quiet`가 아니면 `run`이 "warnings raised by the run:" 아래에 출력합니다. 경고 없이 안내만
있으면(예: `I-VERY-HOT`) "notes on the run:" 아래에 나옵니다.
`simcase optimize --strict`와 `simcase uncertainty --strict`도 같은 규칙을 따릅니다. 첫 실행 전에 모델을 확인하고,
실행 가운데 하나라도 경고를 내면 결과를 쓴 뒤 3으로 끝납니다. 

해석기나 그 아래 라이브러리가 Python 경고를 낼 수도 있습니다. 실행에서 나는 이런 경고는 모두 `physics.<name>`의 진단이 됩니다.
따로 코드가 있으면 그 코드, 없으면 `W-ENGINE`이므로 `--strict`가 세고 `accept`로 인정할 수 있습니다. `W-ENGINE`은 어느 라이브러리의
어떤 경고든 될 수 있으므로, 경고의 클래스나 글의 12자 이상으로 하나씩 지정해 인정합니다:
`"accept": {"W-ENGINE": {"NewEngineWarning": "<이유>", "the colour map": "<이유>"}}`. 지정하지 않은 것은 인정되지 않습니다.
종류마다 있는 일반 코드 `W-BUOYANT-ENGINE`, `W-LAMINATE-ENGINE`, `W-MHD-ENGINE`, `W-MOVING-ENGINE`, `W-RADIATION-ENGINE`도 같은 꼴로 씁니다.
메시지가 클래스로 시작하지 않으면 글의 일부를 쓰십시오.
Python 경고로도 보입니다. `DeprecationWarning`처럼 프로그래머에게 알리는 것과, 글꼴에 없는 글자처럼 matplotlib이 그림에 대해
알리는 것은 뺍니다.

`DocumentError`와 `GeometryError`는 `(message, *, path=None, code="E-CONTRACT",
diagnostics=())`를 받습니다. 모든 종류의 거부처럼 메시지 하나로 낸 거부는 그 메시지를 그대로
출력하고 `E-CONTRACT` 진단 하나로(메시지가 시작하는 경로에) 기록됩니다. 읽기의 거부는 오류마다
한 줄을 출력합니다. `E-CONTRACT` 줄은 그 메시지, 다른 코드는 `<path>: <message> (<code>)`입니다.
한 줄은 경로를 한 번만 적습니다. 이미 `<path>: `로 시작하는 메시지는 몇 번이든 하나만 남기며, 진단은 낸
그대로의 메시지를 지닙니다. 경고와 정보는 `str()`이 아니라 `.diagnostics`에 있습니다.

## 명령줄

```bash
python -m simcase validate model.json [--json] [--strict]
python -m simcase run model.json [-o out] [-q] [--strict]
python -m simcase explain model.json [--json]
python -m simcase fix model.json [--in-place]
python -m simcase optimize spec.json [-o out] [--json] [--workers N] [--strict]
python -m simcase uncertainty spec.json [-o out] [--plan] [--resume] [--workers N] [--json] [--strict]
```

- `validate`는 extent 줄, 요약, 모든 진단을 출력합니다. `--json`은
  `{"valid", "extent", "diagnostics", "defaults_applied", "resolved_inputs"}`를 출력합니다.
- `run`은 메시를 만들기 전에 extent 줄과 진단을 출력하고 `validate`처럼 거부합니다. `log.txt`도
  같은 줄로 시작합니다.
- `explain`은 입력마다 한 줄을 냅니다. 경로, 작성한 텍스트, SI 값, 정식 단위, 형상 숫자의
  `length_unit`; 그다음 열거형 입력(물리 `type`, 지지, `model.type`, `element_order` 등)마다 적힌 값과
  `"kind": "enum"`을 담은 한 줄(`path: value`로 출력); 그다음 각 기본값과 그 이유입니다. 열거형 줄은 문서
  순서입니다.
- `fix`는 fix마다 그 경로의 JSON 문자열이나 숫자 토큰만 바꿔 적용하므로 다른 바이트(공백, 키 순서,
  줄바꿈, 바이트 순서 표시)는 그대로입니다. suggestion은 적용하지 않고, 한 일을 나열하며, 문서가
  전에 해석한 SI 값이 하나라도 비트 단위로 달라지면 쓰지 않습니다. `--in-place`가 없으면 결과를
  출력합니다.

형식 0.2 문서는 모든 명령이 거부합니다(종료 코드 2). `validate`와 `run`은 무엇을 대신 써야 하는지와 함께
`E-FORMAT` 거부를 출력하고, `explain`과 `fix`는 거부합니다. `simcase geometry`도 이름을 밝혀 거부합니다.

## Python

```python
from simcase import Document
from simcase import reader

doc = Document.load("model.json")       # .loads(text), .from_dict(obj); DocumentError on any error
doc, diagnostics = reader.check(text)    # without raising: for validate, explain, fix
```

| 멤버 | 뜻 |
|---|---|
| `doc.data` | 바뀌지 않는 작성된 트리(숫자가 `Decimal`이므로 `json.dumps`는 거부함) |
| `doc.si` | 해석한 SI 트리. `data`의 키에서 `accept`를 뺀 것이며, 물리량 문자열은 SI float, 태그 배열과 짧은 목록은 목록, 복소 값은 `complex`, 개수는 `int`, 형상 숫자는 미터 |
| `doc.exact(path)`, `doc.pm(path)`, `doc.um(path)` | 정확한 유리수 SI 값; 형상 숫자의 pm 개수; 정확한 값에서 얻은 마이크로미터(`si / 1e-6`은 쓰지 않음) |
| `doc.degrees(path)` | 메셔가 받는 각도 숫자. `deg`로 썼으면 작성한 숫자 |
| `doc.authored(path)`, `doc.resolved_inputs()` | 작성한 토큰; `{path: {authored, value, unit[, length_unit]}}` |
| `doc.defaults_applied`, `doc.diagnostics`, `doc.extent_lines()` | 위와 같음 |
| `doc.canonical_json(separators=(",", ":"))` | `data`를 정렬하고 10진수를 보존한 JSON. 0.2 문서에서는 `json.dumps(data, sort_keys=True, ...)`가 주던 바이트이며 결과 스냅샷 보호에 씀 |
| `doc.source_bytes`, `doc.save(path)` | 읽은 바이트; 0.3 문서는 읽은 그대로 저장 |
| `doc.with_value(path, si, exact)` | 해석한 값 하나를 바꾼 사본(sweep 지점) |

`simcase.quantities`는 등록부 함수(`q`, `convert`, `menu`, `quantity`, `names`, `format`)를
다시 내보냅니다. `simcase.results_common`은 모든 0.3 결과가 함께 쓰는 것을 담습니다. 값 객체
`{"value", "unit"}`, 태그 배열, exp(−iωt) 규약의 복소 값, `field_*` 맵, 요약 envelope
(`diagnostics`, `defaults_applied`, `resolved_inputs`, `extent`, `timing.wall_time`),
`metadata_json`, `model.json`(작성한 바이트), `log.txt` 머리말입니다.
`simcase.export.inject_field_data`는 VTU 단위 메타데이터를 넣습니다. ASCII `UInt8` 배열 두 개
`units`와 `conventions`를 담은 `<FieldData>` 블록이며, 각 배열은 JSON 객체의 UTF-8 바이트입니다
(`String`은 meshio 5.3이 다시 읽지 못하고, meshio는 VTU를 쓸 때 field data를 버립니다). layout이
`export.RETIRED_LAYOUTS`에 있는 `fields.npz`는 이름을 밝혀 거부합니다. 각 종류의 단계가 식별자를
바꿀 때 이 표를 채웁니다.

## 검사

| 검사 | 시험 |
|---|---|
| 정확한 읽기: `"200 GPa"`, `"200000 MPa"`, `"2e11 Pa"`는 같은 double; `"25 degC"`는 298.15에 가장 가까운 double; 긴 리터럴은 그 텍스트에서; 마이크로미터와 각도는 정확한 값과 작성한 값에서 넘김; `model.json`은 읽은 바이트와 같음; Python dict는 그 JSON 텍스트처럼 해석; BOM과 UTF-16; `-0`; 제공 문서에 음의 0이 없음; `doc.data`에 `json.dumps`를 부르지 않음; 거부의 `str()` | `tests/simcase/test_reader.py` |
| `canonical_json()`이 모든 예제, 내장 예제, 비교 도구 fixture에서 `json.dumps`의 바이트를 줌 | `tests/simcase/test_reader.py` |
| 고정한 슬롯 표가 생성기와 같음; 물리량 슬롯은 문서나 재료 자리에 둔 등록부 물리량을 가리킴; 변환한 모든 예제와 fixture에서 `physics`, `study.tracking`, `results.mode_overlap`(종류의 슬롯) 밖의 경로가 슬롯 하나에 정확히 맞음; 어느 슬롯에도 없는 경로는 `E-KEY-UNKNOWN` | `tests/simcase/test_slots.py` |
| `validate`, `run`, `explain`, `fix`와 종료 코드; 결과 도우미; `xml.etree`와 meshio로 다시 읽은 VTU 메타데이터; 은퇴한 layout | `tests/simcase/test_cli_units.py` |
| 0.3의 버전 1 형상: 배치 이전 형상의 수가 뜻하는 pm 모델, 어떤 길이 단위에서나 같은 설계 속도, 형상 실험실 화면; 이름을 밝혀 거부하는 형식 0.2 문서; 코드와 경로를 가진 거부 | `tests/simcase/test_geometry_units.py` |
| 은퇴한 커널 계약(C11b까지 커널 넘기기를 검사한 형식 0.2 `em.modes2d` 검증기)의 검사마다 같은 결함을 형식 0.3이 코드와 경로로 거부; 벡터 스윕의 추적 설정 검사는 전처럼 넘기기에도 남음 | `tests/simcase/test_units_em.py` |
| 어떤 단계도 메모 텍스트를 걸러 진단을 넘기지 않음(P2-9, `packages/simcase/src`를 grep) | `tests/simcase/test_reader.py` |

어느 내장 종류가 형식 0.3을 읽는지에 좌우되지 않도록 이 시험들은 시험 전용 종류
(`tests/simcase/units_toy_kind.py`)에서 돕니다.

## 아직 하지 않은 것

- 남은 코드는 그것이 필요한 종류가 그 단계에서 냅니다(`E-SPECTRAL`은 분광 키를 둘 이상 준 항목에
  `em.modes2d`가, `I-DEFAULT-BOUNDARY`는 열, 전기·Joule, 역학, `em.modes2d`가, `E-OUTSIDE-VALID`는 `joule.temperature2d`가, `W-GAUGE-ATMOSPHERIC`과 `E-ABSOLUTE-AS-LOAD`는
  역학이 냅니다). `I-DEFAULT-BOUNDARY`는 이름이 아니라 곡선과 면을 봅니다. 선택이 잡은 옆면은 조건이 있는 것이고, 일부만 잡은 옆면은
  그 옆면의 일부("a part of")라고 알립니다.
- 슬롯의 JSON Schema와 생성 문서 표.
