# 매개변수 스윕의 한 점

[English](../../../../../packages/simcase/sweep_point.md) | **한국어**

[simcase 개요](overview.md)

매개변수 스윕은 한 모델을 한 물리량의 여러 값에서 실행합니다. 각 실행이 *점*입니다. 점은
작성된 문서에서 값 하나만 바꾼 문서입니다.
[`simcase.sweep`](../../../../../../packages/simcase/src/simcase/sweep.py)의 공개 함수 두 개가 점을
만듭니다.

```python
from simcase import examples, sweep_point, sweep_values

tree = examples.EXAMPLES["thermal_boundary"]            # 작성된 문서(dict)
base = tree["physics"]["heat1"]["thermal_conductivity"]  # "2 W/(m K)"
values = sweep_values({"unit": "W/(m K)", "values": [1, 2, 4]}, base=base)
# ["1 W/(m K)", "2 W/(m K)", "4 W/(m K)"]
point = sweep_point(tree, "physics.heat1.thermal_conductivity", values[2])
# 새 작성 트리; `tree`는 바뀌지 않습니다
```

두 함수는 문서 형식, 물리 종류, 결과 기록을 더하지 않고 아무것도 실행하지 않습니다. 점은 보통
문서이며 다른 문서처럼 읽고 실행합니다. 스윕의 점들을 실행하는 일과 Studio에 보여 주는 일은 이
함수들의 범위가 아닙니다.

두 함수는 받지 않는 값, 경로, 문서에 대해 `simcase.DocumentError`만 냅니다. 그래서 호출자는 스윕
전체를 `except` 하나로 감쌀 수 있습니다.

## `sweep_point(document, parameter, value, *, check=True)`

- **`document`** 는 작성 트리(`dict`)이거나 `simcase.Document`이며, 후자는 그 `data`를 씁니다.
  입력은 바뀌지 않습니다. 함수는 깊은 복사본에서 일합니다.
- **결과**는 그 복사본에서 잎 하나만 바꾼 것입니다. 키 순서가 바뀌지 않고 다른 값은 다시 쓰이지
  않습니다. `value`가 잎의 작성 값과 같아도 결과는 새 트리입니다.
- **`value`는 받은 그대로 씁니다.** 문자열은 그 문자열로, 수는 그 수로 남습니다(`int`, `float`,
  `Decimal`, 또는 `numpy.int64` 같은 다른 라이브러리의 수). 숫자 한 자리도 바꾸지 않고 단위
  표기도 바꾸지 않으므로, 잎의 작성 값 그대로의 점은 글자 그대로 기준 문서입니다.
- **`check=True`**(기본값)는 점을 공개 리더 `simcase.Document.from_dict`로 읽고 그
  `DocumentError`를 그대로 내보냅니다. 손으로 고친 같은 문서와 코드, 경로, 문구가 같습니다.
- **`check=False`** 는 아무것도 읽지 않고 점을 돌려줍니다. 거부된 점을 기록하려는 호출자를 위한
  것입니다. 호출자가 읽지 말라고 했으므로, 리더가 다른 이유로 거부할 문서(예: 이름이 아닌 물리
  `type`)도 점으로 돌아옵니다.

트리는 수를 받은 그대로 담으며 `Decimal`도 포함합니다. `json.dumps`는 `Decimal`을 쓰지 못합니다.
점은 읽은 뒤 문서를 저장해서 쓰십시오: `simcase.Document.from_dict(point).save(path)`. 리더가 받은
수를 먼저 제 형태로 바꾸므로(`Fraction`이나 numpy 수 포함) 리더가 받는 모든 점에 쓸 수 있습니다.
`simcase.reader.dumps(point)`는 수가 `int`, `float`, `Decimal`인 점을 쓰인 그대로 쓰고,
`Fraction`이나 numpy 수에는 `TypeError`를 냅니다.

### 어느 잎인가: 경로 규칙

`parameter`는 잎 하나를 가리킵니다. 형상 매개변수의 값, 물리 항목의 물리량 하나, 또는 문서에 쓴 재료
레코드의 스칼라 물성 하나입니다.

| 형태 | 잎 |
|---|---|
| `geometry.parameters.<name>.value` | 있는 형상 매개변수의 값 |
| `physics.<entry>.<key>` | 물리 항목에 바로 쓴 물리량. 예: `physics.heat1.thermal_conductivity` |
| `physics.<entry>.<key>.<name>` | 이름 아래의 물리량. 예: `physics.heat.prescribed_temperature.z0` |
| `physics.<entry>.convection.<면>.<값>`, `physics.<entry>.radiation.<면>.<값>` | 한 면의 `heat_transfer_coefficient`나 `emissivity`, 그리고 그 `ambient_temperature`. 예: `physics.heat1.convection.right.heat_transfer_coefficient` |
| `materials.<material>.<property>` | 문서에 쓴 재료 레코드의 물성. 예: `materials.steel.thermal_conductivity` |
| `<벡터의 경로>[<n>]`, `<벡터의 경로>.<x>` | 물리 항목에 쓴 벡터의 한 성분. 목록이면 0부터 세는 번호(`physics.solid.traction.right[2]`), 객체면 이름(`physics.solid.prescribed_displacement.left.x`) |

경로는 `.`에서 나눕니다. `physics`, 항목, 키 순서입니다. 키가 객체를 담고 있으면 **키 뒤의 전부가
점을 포함해 이름 하나**이고, 그 객체의 키여야 합니다. 경계 이름에는 점이 들어가므로
`physics.heat.prescribed_temperature.domain.z1`은 키 `domain.z1`을 가리킵니다. 키가 값을 담고
있으면 경로는 키에서 끝납니다.

리더가 쓰는 경로 표기도 받습니다. 리더의 거부와 `Document.resolved_inputs()`는 평범한 단어가 아닌
이름을 따옴표로 씁니다. `physics.heat.heat_source_density["Si (top)"]`은
`physics.heat.heat_source_density.Si (top)`과 같은 잎입니다.

물리 잎은 **그 항목 자신의 종류**의 슬롯 표가 물리량으로, 또는 항목에 쓴 재료 물성으로 읽을 때
단일 물리량입니다(리더가 `study.parameter`에 쓰는 규칙). 주석이 붙은 값
`{"value": ..., "accept": {...}}`의 `value`도 그 물리량입니다. 열거값(`type`, `formulation`, 경계
종류), 객체, 목록, 종류가 모르는 키는 아닙니다. 다중물리 문서는 단일 물리 문서처럼 항목별로
판단합니다.

성분은 그것을 담은 값을 종류가 짧은 목록(`["0 Pa", "0 Pa", "-1 MPa"]`)이나 이름 붙은 성분의 객체로 읽을 때 잎입니다.
`physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]`처럼 다른 잎보다 깊은 곳에 있어도 됩니다. 이런 깊은 키
아래에서 점이 있는 이름은 따옴표로 씁니다. 벡터 전체, 없는 번호, 주어지지 않은 성분, 종류가 `[아래, 위]` 범위로 읽는 값, `{"unit", "values"}`나
`accept`와 함께 쓴 벡터는 쓸 경로나 형태를 알려 주며 거부합니다(`parameter`에서 `E-CONTRACT`). `optimize`, `uncertainty`, `fit`도
성분을 변수로 받습니다. 같은 성분을 두 번 적으면 거부합니다.

재료 잎은 문서의 `materials` 블록에 쓴 레코드의 물성입니다. 물리량 텍스트나 수여야 하고, 문서의 물리
종류 가운데 하나의 슬롯 표가 그것을 재료 물성으로 읽어야 합니다. 그래서 어느 종류도 읽지 않는 키는
잎이 아닙니다. 라이브러리 참조(`"physmat:..."`), 표, 모델, 주석이 붙은 값, 레코드 자체는 이름을 밝혀
거부합니다(아래 표).

아무 데도 쓰이지 않는 매개변수도 받고, 작성 값이 식인 매개변수도 받습니다. 점은 그 식을 값으로
바꿉니다. 리더는 손으로 고친 문서에서 둘 다 받습니다.

### 문서의 study가 이미 스윕하는 값

`"study": {"type": "sweep", "parameter": ..., "values": ...}`가 있는 문서는 study의 값들을
실행합니다. 같은 값의 점은 읽을 때는 문제없이 통과하고 실행에서는 무시됩니다. 그래서
`sweep_point`는 두 `check` 값 모두에서 거부합니다.
`'physics.em1.vacuum_wavelength' is already swept by this document's study
(study.parameter); a run would use the study's values, not the point's`. 그런 문서의 다른 잎은
받으며 `study` 블록은 그대로 둡니다.

### 식이 스윕 값이 아닌 이유

`value`는 `"5 um"` 같은 물리량 문자열이거나, 비율이면 유한한 수입니다. 식(`"2 * w"`)이나
매개변수 이름(`"w"`)은 거부합니다. 리더는 매개변수의 값으로 식을 받지만, 점은 수 하나이고 식은
점을 다른 매개변수에 의존하게 만들기 때문입니다.

문자열은 리더가 물리량 문자열로 읽을 때 물리량 문자열입니다(`physmat.units.is_quantity_text`).
수와, 표기 표나 알려진 거부 표기 목록에 있는 단위를 공백으로 나눈 것입니다. 붙여 쓴 `%`와 도
기호, 앞뒤 공백과 겹친 공백도 읽습니다. 그 밖의 문자열을 어떻게 다루는지는 `check`에 따라
다릅니다.

### `sweep_point`가 거부하는 것과 리더가 먼저 말하는 때

두 `check` 값 모두, 무엇을 읽기 전에:

| 요청 | 코드 | 경로 | 메시지 |
|---|---|---|---|
| `parameter`가 문자열이 아니거나 문서에서 아무것도 가리키지 않음(형상 경로의 오타 포함) | `E-CONTRACT` | `parameter` | `'<path>' names no value of this document; a sweep names geometry.parameters.<name>.value or one quantity of a physics entry` |
| 문서에 있지만 매개변수의 `value`가 아닌 형상 경로(`.range`, `.kind`, 피처 좌표, `domain.zmax`) | `E-CONTRACT` | `parameter` | `'<path>' is not a value that can be swept; sweep the parameter that feeds it (geometry.parameters.<name>.value)` |
| `mesh` 또는 `geometry`, `physics`, `materials`가 아닌 다른 블록 아래의 경로 | `E-CONTRACT` | `parameter` | `only a geometry parameter or a physics quantity can be swept; '<path>' is neither` |
| `materials.<material>.<property>`가 아닌 재료 경로(레코드 자체, 또는 물성 안쪽의 경로) | `E-CONTRACT` | `parameter` | `'<path>' is not a property of a material record; a sweep names materials.<material>.<property>` |
| 라이브러리 참조인 재료 물성 | `E-CONTRACT` | `parameter` | `'<path>' is a library reference (physmat:...); only a value written in the document can be swept` |
| 주석이 붙은 값, 모델, 표, 다른 객체인 재료 물성 | `E-CONTRACT` | `parameter` | `'<path>' is a table, not one scalar property; only a quantity text or a number can be swept` (형태마다 같은 방식) |
| 문서의 어느 물리 종류도 스칼라 물성으로 읽지 않는 재료 물성 | `E-CONTRACT` | `parameter` | `'<path>' is not a scalar property that this document's physics reads` |
| 단일 물리량이 아닌 물리 잎 | `E-CONTRACT` | `parameter` | `'<path>' is not a single quantity` |
| 문서의 study가 스윕하는 잎 | `E-CONTRACT` | `parameter` | `'<path>' is already swept by this document's study (study.parameter); a run would use the study's values, not the point's` |
| double에 담기에 너무 큰, 정수도 십진수도 아닌 수(`Fraction`): 리더는 그런 수를 double로 읽고 double이 없으면 예외를 내므로, 쓰기 전에 거부함. 지수 한도를 넘는 수는 아래 행의 문구 | `E-VALUE-FORM` | `value` | `the sweep value is beyond the largest double (about 1.8e308); a number that is not an integer or a decimal is read through its double` |

**`check=True`이면 리더가 먼저 말합니다.** 위 표의 행을 빼면, 값을 쓰고 점을 읽습니다. 리더가
거부하면 그 거부가 답입니다. 모르는 단위(`E-UNIT-UNKNOWN`, 그 물리량이 받는 단위와 함께), 없는
단위, 다른 차원의 단위, `null`, 목록, 리더의 한도를 넘는 수가 그렇습니다. `sweep_point` 자신의
거부는 리더가 받지만 스윕은 받지 않는 것에만 남습니다.

| 리더가 받은 값 | 코드 | 경로 | 메시지 |
|---|---|---|---|
| 식 또는 매개변수 이름 | `E-VALUE-FORM` | `value` | `'2 * via_w' is an expression; a sweep value is one quantity such as "5 um" (or a number for a ratio)` |
| 비율에 문자열로 쓴 수 | `E-VALUE-FORM` | `value` | `'0.25' is text; pass the number 0.25 for a ratio` |
| 십진 지수가 1000을 넘지만 리더가 다른 수로 읽는 수(10^-5000의 `Fraction`은 0으로 읽음) | `E-VALUE-FORM` | `value` | `the sweep value has a decimal exponent beyond 1000, which no document number has` |

**`check=False`이면 아무것도 읽지 않으므로** `sweep_point`가 혼자 값을 판단합니다.

| 값 | 코드 | 경로 | 메시지 |
|---|---|---|---|
| 물리량 문자열이 아닌 문자열 | `E-VALUE-FORM` | `value` | `'350 furlong' is not a quantity string (a number, one space and a unit, such as "5 um")` |
| 문자열로 쓴 수 | `E-VALUE-FORM` | `value` | `'0.25' is text; pass the number 0.25 for a ratio` |
| 문자열도 수도 아님(`None`, 목록, `bool`) | `E-VALUE-FORM` | `value` | `a sweep value is a quantity string such as "5 um" or a number, not null` |
| NaN 또는 무한대 | `E-VALUE-FORM` | `value` | `the sweep value is not a finite number` |
| 십진 지수가 1000을 넘는 수 | `E-VALUE-FORM` | `value` | `the sweep value has a decimal exponent beyond 1000, which no document number has` |

### 리더가 정하는 것

나머지는 모두 리더가 정하며, 손으로 고친 문서에 주는 코드, 경로, 문구 그대로입니다.
`sweep_point`는 이 규칙을 하나도 갖고 있지 않습니다.

| 값 | 리더의 답 |
|---|---|
| 매개변수의 `range` 밖 | `geometry.parameters.<name>.value`에서 `E-DOMAIN` |
| 길이 매개변수나 단위가 있는 물리량에 단위 없는 수 | `E-UNIT-MISSING` |
| 비율 매개변수에 물리량 문자열 | `E-VALUE-FORM` |
| 다른 차원의 단위(길이에 `"5 K"`) | 그 잎에서 `E-UNIT-DIMENSION` |
| 표기 표에 없는 단위 | 그 잎에서 `E-UNIT-UNKNOWN` |
| 두께를 0 이하로 만들거나, 상자를 뒤집거나, 선택을 비우거나, 고정 온도를 안쪽 면에 두는 값 | 리더나 종류가 내는 거부, 그 거부가 가리키는 경로 |

## `sweep_values(values, base=None)`

`sweep_values`는 목록이나 범위를 `sweep_point`가 받는 값으로 바꿉니다. 단위가 있으면 물리량 문자열
`"<수> <단위>"`, 없으면 수입니다.

| `values` | 뜻 |
|---|---|
| `{"unit": "um", "values": [2, 5, "10.0"]}` | 태그된 배열: 수 또는 십진 리터럴, 단위는 한 번만 씀 |
| `[0.25, 0.5]` | 단순 목록: 비율이나 무차원량 |
| `{"unit": "um", "from": 2, "to": 10, "count": 5}` | 범위: 비율이면 단위를 생략할 수 있음 |

이 함수는 스윕하는 물리량을 모릅니다. 단위의 차원을 검사하지 않습니다(점을 읽을 때 리더가
검사합니다). 한 번의 호출은 값을 최대 100,000개 씁니다.

### 수 하나에 표기 하나

각 항목은 십진수로 읽습니다. 문자열은 그 리터럴로(물리량 문자열의 수 문법
`[+-]?digits[.digits][e[+-]digits]`), `Decimal`은 그대로, 정수는 정확히, `float`와 그 밖의 수
(`Fraction`)는 그 double의 가장 짧은 `repr`로 읽으므로 `0.1`은 십진수 0.1을, `Fraction(1, 3)`은
십진수 0.3333333333333333을 뜻합니다. numpy `float32`의 0.1은 리더가 읽는 대로 그 double의
십진수 0.10000000149011612입니다. 수 글과 `Decimal`은 리더가 수 글을 읽는 대로 소수점 양쪽에
각각 최대 4,300자리를 가집니다. 크기는 수를 글로 써 보지 않고 그 길이로 판단합니다. 그 십진수를 하나의 정규 표기로 쓰므로 `5`,
`5.0`, `"5.00"`은 같은 점 문서를 줍니다.

| 규칙 | 입력 | 표기 |
|---|---|---|
| 0은 부호 없이 `0` | `0.0`, `"-0.0"`, `"0e5"` | `0` |
| 소수부 끝의 0을 지우고, 남은 소수점도 지움 | `"2.50"`, `"10.0"` | `2.5`, `10` |
| 맨 앞 자릿수의 십진 지수가 −7에서 15 사이면 위치 표기 | `"1e-7"`, `1e12`, `"1.5e15"` | `0.0000001`, `1000000000000`, `1500000000000000` |
| 그 밖에는 한 자리, 소수점과 나머지(있으면), `e`와 지수. `+`와 지수 앞의 0은 없음 | `"1e-08"`, `"2.5E+16"`, `10**16` | `1e-8`, `2.5e16`, `1e16` |
| 음수는 앞에 `-`, `+`는 쓰지 않음 | `"-2.50"`, `"+7"` | `-2.5`, `7` |

단위는 받은 것에 `physmat.units.normalize`(리더의 문자 별칭이므로 `µm`은 `um`이 됩니다)만 적용해
쓰고 변환하지 않습니다. `0.01 mm`는 `0.01 mm`로 남습니다. 수와 단위 사이에는 공백 하나가
있습니다.

단위가 없으면 항목은 그 표기의 `Decimal`입니다. 그래서 `sweep_values([2.0])`은 `Decimal("2")`를
주며, `mode_count` 같은 개수는 이를 받지만 손으로 쓴 `2.0`은 거기서 거부됩니다. 그 차이가
중요하면 손으로 고칠 때 넣을 값을 넘기십시오.

### 범위

점은 `i = 0 … count − 1`에 대해 `from + (to − from)·i/(count − 1)`이며, 십진 표기에서(`float`는
가장 짧은 `repr`로) 정확한 유리수 연산으로 구합니다. 그래서 `0.1 … 0.3`의 세 점은 배정밀도의
`0.20000000000000004`가 아니라 `0.2`를 줍니다. `count`는 2에서 100,000까지의 정수이고 `from`은
`to`와 다릅니다. 내려가는 범위는 준 순서대로 나옵니다. 두 끝은 받은 십진수 그대로입니다.

안쪽 점은 다음 규칙으로 씁니다. `h`는 간격 `(to − from)/(count − 1)`입니다.

1. 유효 숫자 34자리 이하의 유한 소수인 점은 정확히 씁니다. `1.0000000000001 … 1.0000000000002`의
   세 점은 `1.00000000000015`를 줍니다.
2. 그 밖의 점은 `m = floor(log10 |h|)`일 때 십진 자리 `10^(m − 11)`에서 절반은 짝수 쪽으로
   반올림합니다. 점이 아니라 **간격의** 유효 숫자 12자리입니다. `0 … 1`의 네 점은 `0`,
   `0.333333333333`, `0.666666666667`, `1`입니다.

따라서 쓰인 점은 모두 정확한 값에서 `5·10⁻¹²·|h|` 안에 있고, 점들은 두 끝 사이에서 엄격히
순서대로이며, 한 범위의 두 점이 같은 수가 되는 일은 없습니다.

### 기준값

`base`는 스윕하는 잎의 작성 값이며 문서가 담고 있는 그대로입니다. 수로서 `base`와 같고 정규화한
단위가 같은 항목은 **기준값의 작성 표기**로 쓰고, 나머지 항목은 모두 정규 표기로 씁니다.

```python
sweep_values({"unit": "W/m^3", "values": [1e12, 2e12]}, base="1e12 W/m^3")
# ["1e12 W/m^3", "2000000000000 W/m^3"]
```

Studio의 메시 재사용 키와 "No need to run" 검사는 문서의 수를 쓰인 그대로 해시합니다. `base`를
주면 기준값의 점은 바이트 단위로 기준 문서이므로, 기준 문서에 이미 있는 결과나 메시를 다시
찾습니다.

- 같은 단위만 해당합니다. 다른 단위로 쓴 기준값(`um` 값들에 대한 `"0.01 mm"`)은 길이가 같아도
  어느 항목과도 맞지 않습니다.
- 식인 기준값은 어느 항목과도 맞지 않습니다.
- 단위가 없으면 기준값은 수이고, 맞는 항목은 작성된 그 수입니다. 이때 목록은 섞입니다. 기준값은
  그대로(`float` 5.0은 `5.0`으로 쓰임), 나머지는 정규 `Decimal`(`5`로 쓰임)입니다.
- 중복은 기준값을 쓰기 전에 수치 동등으로 찾으므로, 기준값의 표기 때문에 같은 값이 두 번 생기지
  않습니다.

### `sweep_values`가 거부하는 것

| 입력 | 코드 | 경로 | 메시지 |
|---|---|---|---|
| 빈 목록 | `E-VALUE-FORM` | `values` | `sweep values need at least one value` |
| 수도 십진 리터럴도 아닌 항목(식, 물리량 문자열, `bool`) | `E-VALUE-FORM` | `values[i]` | `values[2]: a number such as 2.5; the unit is written once, in "unit"` |
| 같은 수인 두 항목 | `E-VALUE-FORM` | `values[j]`, 뒤의 것 | `values[1] and values[3] are the same value (5 um)` |
| NaN 또는 무한대 | `E-VALUE-FORM` | `values[i]` | `values[0] is not a finite number` |
| 십진 지수가 1000을 넘는 수 | `E-VALUE-FORM` | `values[i]` | `values[1] has a decimal exponent beyond 1000, which no document number has` |
| 두 끝은 한도 안이지만 그 한도를 넘는 범위의 안쪽 점(`-1e-1000`에서 `1e-1000`까지 4점) | `E-VALUE-FORM` | `values` | `point 1 of the range has a decimal exponent beyond 1000, which no document number has; choose ends or a count that keep every point within it` |
| 소수점 한쪽의 자릿수가 4,300을 넘는 수 | `E-VALUE-FORM` | `values[i]`, 범위의 끝이면 `values` | `values[0] is a number with 4,301 digits after its point; at most 4,300 are read on each side` |
| double이 없는, 정수도 십진수도 아닌 수(`Fraction`) | `E-VALUE-FORM` | `values[i]` | `values[0] is beyond the largest double (about 1.8e308); a number that is not an integer or a decimal is read through its double` |
| `count`가 2 미만이거나 정수가 아니거나 `from`이 `to`와 같은 범위 | `E-VALUE-FORM` | `values` | `a range needs from ≠ to and a count of at least 2` |
| 점이 100,000개를 넘음 | `E-VALUE-FORM` | `values` | `a range has at most 100,000 points; its count is larger` |
| `values`와 `from`/`to`/`count`를 함께 줌 | `E-VALUE-FORM` | `values` | `give a list of values or a range, not both` |
| `unit`, `values`, `from`, `to`, `count`가 아닌 키 | `E-KEY-UNKNOWN` | `values` | `'units' is not a key of sweep values; they take "unit" with "values", or "unit" with "from", "to" and "count"` |
| `values`도 범위도 없거나, 범위의 키 하나가 없음 | `E-KEY-MISSING` | `values` | `a range needs "to" beside "from" and "count"` |
| 목록도 객체도 아님; 목록이 아닌 `values`; 단위 표기가 아닌 `unit` | `E-VALUE-FORM` | `values` | `the "unit" of sweep values is a unit text such as "um", not a number` |

범위의 끝은 `values`에서 항목의 문구로 거부하며, 색인 자리에 `from`이나 `to`가 들어갑니다. 지수의
한도는 리더의 것입니다. 리더는 손으로 고친 문서에서도 그런 수를 거부합니다.

## 점 실행: `run_points(points, *, workers=None, max_nodes=50_000, on_result=None)`

`simcase.run_points`는 문서 트리 목록(예: 스윕 점)을 실행합니다. 점마다 최적화기가 점을 실행하듯
읽고, 실행하고, 실행의 `summary.json`을 데이터로 돌려줍니다. 불확도 분석기도 표본을 같은 함수로
실행합니다.

```python
from simcase import examples, run_points, sweep_point, sweep_values

tree = examples.EXAMPLES["thermal_boundary"]
values = sweep_values({"unit": "W/(m K)", "values": [1, 2, 4, 8]}, base="2 W/(m K)")
points = [sweep_point(tree, "physics.heat1.thermal_conductivity", v) for v in values]
if __name__ == "__main__":                    # workers를 쓰는 스크립트에는 이 가드가 필요함: 아래 참고
    results = run_points(points, workers=2)
    for r in results:
        print(r["index"], r["status"], r["summary"]["maximum_temperature"] if r["status"] == "ok" else r["error"])
```

**결과.** 점마다 항목 하나를 점 순서대로 줍니다. `{"index": i, "status": "ok", "summary": {...}}`
또는 `{"index": i, "status": "failed", "error": "<ExceptionType>: <message>"}`입니다. 실패한 점은 다른
점을 멈추지 않습니다.

**`workers`.**
- **None**(기본)이면 점을 이 프로세스에서 하나씩 실행합니다.
- **양의 정수 N**이면 작업자 프로세스 N개에서 실행합니다. 그 밖의 값은 프로세스를 띄우기 전에
  거부합니다.

**`on_result(entry)`**는 점이 끝날 때마다, 끝난 순서대로 이 프로세스에서 불립니다. 여기서 예외가
나면 실행이 멈추고, 예외가 전파되기 전에 모든 작업자를 끝냅니다.

### 작업자 프로세스

- **같은 결과.** 작업자 수와 상관없이 목록은 같습니다. 각 요약의 `timing` 블록만 빼면 바이트
  단위로 같습니다. 벽시계 시간은 직렬 실행 둘 사이에서도 다르기 때문입니다. 불확도 분석기의
  `uncertainty.json`은 벽시계 시간을 담지 않으므로, timing까지 포함해 작업자가 있든 없든 바이트 단위로
  같습니다.
  - **측정.** 코어 4개 Linux에서 OpenBLAS의 SkylakeX와 Haswell 커널로 쟀습니다. 평판의 불확도
    보고서에서는 직렬 실행을 BLAS 스레드 하나와 부모 기본값 4로 쟀고, 차이는 없었습니다.
  - **여러 스레드로 돈 직렬 실행은 다를 수 있음.** 더 큰 모델에서는 여러 스레드 BLAS가 풀이를
    작업자의 한 스레드 BLAS와 다르게 반올림할 수 있습니다. 최적화기 자신의 산술은 그렇지
    않습니다([최적화 안내](optimization.md#작업자-프로세스)).
    바이트 동일성은 작업자 수 사이, 그리고 스레드 하나로 돈 직렬 실행(`OPENBLAS_NUM_THREADS=1`,
    `OMP_NUM_THREADS=1`)과의 사이에서만 주장하고, 여러 스레드로 돈 직렬 실행과는 주장하지 않습니다.
    `simcase` 명령은 [스레드 하나](../../guide/execution-paths.md#blas-스레드-수)로 시작하고, 직접 쓴 Python
    프로그램은 그렇지 않습니다. 다른 BLAS 라이브러리나 기계에서도 주장하지 않습니다.
- **모든 OS에서 spawn.** 작업자는 `spawn` 시작 방식으로 띄우므로 Linux도 macOS, Windows와 같게
  동작합니다. 작업자는 자신을 띄운 프로그램의 main 모듈을 import하므로, 스크립트는 작업을
  `if __name__ == "__main__":` 아래에서 실행해야 합니다. 그렇지 않으면 그 import가 작업을 다시
  시작합니다. 그때는 멈추지 않고, 그 가드를 밝힌 문구로 곧바로 거부합니다.
  - `python -c`, 대화형 인터프리터, 노트북은 main 파일이 없어서 그대로 동작합니다.
  - 표준 입력에서 읽은 코드(`python - < script.py`)는 작업자가 import할 수 없어서 거부합니다.
- **작업자마다 스레드 하나.** 작업자는 `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`,
  `VECLIB_MAXIMUM_THREADS`를 1로 두고 시작하므로, 작업자 N개는 코어를 대략 N개 씁니다. 이
  프로세스의 환경은 그대로 둡니다.
- **작업자에는 상태가 없음.** 작업자는 점을 하나씩 받고, 점 사이에 아무것도 남기지 않습니다.
- **결과 없이 끝난 작업자**(kill, 메모리 부족, 컴파일된 코드의 충돌)의 점은 새 작업자에서 한 번 더
  실행합니다. 그 작업자도 끝나면 점은 "the worker process ended without a result 2 times (exit code c)"로
  실패합니다. 종료 코드가 −9이면 Linux에서는 메모리 부족 킬러가 흔한 원인이니 작업자 수를 줄이라는
  말을 덧붙입니다.

**메모리.** 작업자마다 프로그램의 사본을 따로 가지므로, 작업자 N개는 대략 N × (import 비용 + 점 자체의
최대치)를 씁니다. 작업자 하나의 최대 RSS 측정값:

| 작업자 | 최대 RSS |
|---|---|
| simcase만 import하고 아무것도 실행하지 않음 | 103 MiB |
| 2D 평판(절점 수백 개) 실행 뒤 | 103 MiB |
| 절점 48,290개 2D 열 모델(기본 `max_nodes` 근처) 실행 뒤 | 251 MiB |

그래서 절점 48,290개 모델에서 작업자 4개는 약 1 GiB를 씁니다. 작업자의 최대치는 점 200개 동안 늘지
않았습니다.

**시간.** 코어 4개 Linux에서 평판의 불확도 보고서에 걸린 시간:
- 이 프로세스에서 43.8 s, 작업자 1개로 45.8 s(실행 1,024번, 번당 0.04 s);
- 작업자 2개로 25.7 s, 4개로 15.0 s: 2.9배 빨라짐.

작업자 하나를 띄우는 데 약 0.7 s가 들므로, 짧은 점 몇 개는 작업자 없이 더 빠릅니다.

## 성분을 변수로: 등록한 검사

`optimize`, `uncertainty`, `fit`이 성분을 받기 전에 정했습니다
([`tests/simcase/test_sweep_more_values.py`](../../../../../../tests/simcase/test_sweep_more_values.py); Linux x86-64에서 2027-01-02에 잼). 띠는 왼쪽 끝이 잡혀 있고 오른쪽 끝을 t로 당깁니다.
자유단은 u = tL(1 + ν)(1 − 2ν)/(E(1 − ν))만큼 움직입니다.

| 검사 | 기준 | 기준값 | 측정 |
|---|---|---|---|
| V1 성분의 한 값에서 각 기능이 실행하는 문서 | 그 성분을 손으로 적은 문서 | 같은 트리 | 같음 |
| V2 `optimize`: 주어진 u가 되는 t | 닫힌 식 | 1e-3 | 같은 수, 5 MPa |
| V3 `uncertainty`: 정규 분포의 t | 모든 표본에서 u / t가 같음; 표본의 std(u)/평균(u) = std(t)/평균(t) | 1e-8 | 3e-15; 1e-15 |
| V4 `fit`: u에서 구한 t | 닫힌 식 | 1e-6 | 3e-15 |
| V5 벡터 전체, 없는 번호, accept와 함께 적은 벡터 | 쓸 경로를 알리며 그 변수의 `path`에서 거부 | 적은 대로 | 적은 대로 |
| V6 한 성분을 두 가지로 적음 | 같은 값이라고 거부 | 적은 대로 | 적은 대로 |
| V7 전에 받던 변수 | 세 기능의 시험 | 성분을 받지 않는다던 시험 하나 말고는 고치지 않음 | 통과; 대류의 값을 받지 않는다던 시험 둘도 고침 |

## 한계

- **잎 하나.** 점은 값 하나를 바꿉니다. 두 물리량을 함께 스윕하거나 여러 잎이 담은 물리량을
  스윕하려면 그 잎들에 값을 주는 형상 매개변수를 씁니다.
- **이름 아래 객체 안의 값은 몇 가지만.** 위에 적은 대류와 복사의 값, 그리고 벡터의 성분만 잎입니다.
  객체 자체는 "is not a single quantity"이고, 그런 객체 안의 다른 값을 가리키는 경로는 "names no value"입니다.
- **형상은 매개변수로만.** 피처 좌표, 영역 경계, 메시 크기는 스윕 경로가 아닙니다.
- **재료 물성은 로컬 레코드의 스칼라만.** 라이브러리 재료의 물성, 온도 표, 모델은 스윕 경로가
  아닙니다. 대신 로컬 레코드의 스칼라를 스윕합니다.
- **유효성은 리더가 정함.** `sweep_point`는 요청을 검사하고 모델은 검사하지 않습니다. 단위, 범위,
  모든 기하학적 결과는 점을 읽을 때 검사합니다.
- **study 블록.** 문서 최상위의 `study` 블록만 봅니다.
- **실행하지 않음.** 여기서는 점을 메시하거나 풀지 않습니다.

동작은
[`tests/simcase/test_sweep_point.py`](../../../../../../tests/simcase/test_sweep_point.py)가
검사합니다. 이 테스트는 각 점을 손으로 고친 같은 문서와 공개 리더를 통해 비교하고, 이 페이지의
코드 블록을 실행합니다.
