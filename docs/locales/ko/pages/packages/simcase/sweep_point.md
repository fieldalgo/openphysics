# 매개변수 스윕의 한 점

[English](../../../../../packages/simcase/sweep_point.md) | **한국어**

[simcase 개요](overview.md)

매개변수 스윕은 한 모델을 한 물리량의 여러 값에서 실행합니다. 각 실행이 *점*입니다. 점은
작성된 문서에서 값 하나만 바꾼 문서입니다.
[`simcase.sweep`](../../../../../../packages/simcase/src/simcase/sweep.py)의 공개 함수 두 개가 점을
만듭니다.

```python
from simcase import sweep_point, sweep_values

values = sweep_values({"unit": "um", "values": [5, 10, 20]}, base="10 um")
# ["5 um", "10 um", "20 um"]
point = sweep_point(tree, "geometry.parameters.t_ox.value", values[0])
# 새 작성 트리; `tree`는 바뀌지 않습니다
```

두 함수는 문서 형식, 물리 종류, 결과 기록을 더하지 않고 아무것도 실행하지 않습니다. 점은 보통
문서이며 다른 문서처럼 읽고 실행합니다. 스윕의 점들을 실행하는 일과 Studio에 보여 주는 일은 이
함수들의 범위가 아닙니다.

## `sweep_point(document, parameter, value, *, check=True)`

- **`document`** 는 작성 트리(`dict`)이거나 `simcase.Document`이며, 후자는 그 `data`를 씁니다.
  입력은 바뀌지 않습니다. 함수는 깊은 복사본에서 일합니다.
- **결과**는 그 복사본에서 잎 하나만 바꾼 것입니다. 키 순서가 바뀌지 않고 다른 값은 다시 쓰이지
  않습니다.
- **`value`는 받은 그대로 씁니다.** 문자열은 그 문자열로, `int`·`float`·`Decimal`은 그 수로
  남습니다. 숫자 한 자리도 바꾸지 않고 단위 표기도 바꾸지 않으므로, 잎의 작성 값 그대로의 점은
  글자 그대로 기준 문서입니다.
- **`check=True`**(기본값)는 점을 공개 리더 `simcase.Document.from_dict`로 읽고 그
  `DocumentError`를 그대로 내보냅니다. 손으로 고친 같은 문서와 코드, 경로, 문구가 같습니다.
  **`check=False`** 는 점을 읽지 않고 돌려줍니다. 거부된 점을 기록하려는 호출자를 위한 것입니다.

### 어느 잎인가: 경로 규칙

`parameter`는 잎 하나를 가리킵니다. 형상 매개변수의 값이거나 물리 항목의 물리량 하나입니다.

| 형태 | 잎 |
|---|---|
| `geometry.parameters.<name>.value` | 있는 형상 매개변수의 값 |
| `physics.<entry>.<key>` | 물리 항목에 바로 쓴 물리량. 예: `physics.heat1.thermal_conductivity` |
| `physics.<entry>.<key>.<name>` | 이름 아래의 물리량. 예: `physics.heat.prescribed_temperature.z0` |

경로는 `.`에서 나눕니다. `physics`, 항목, 키 순서입니다. 키가 객체를 담고 있으면 **키 뒤의 전부가
점을 포함해 이름 하나**이고, 그 객체의 키여야 합니다. 경계 이름에는 점이 들어가므로
`physics.heat.prescribed_temperature.via.z1`은 키 `via.z1`을 가리킵니다. 키가 값을 담고 있으면
경로는 키에서 끝납니다.

아무 데도 쓰이지 않는 매개변수도 받고, 작성 값이 식인 매개변수도 받습니다. 점은 그 식을 값으로
바꿉니다. 리더는 손으로 고친 문서에서 둘 다 받습니다.

### 식이 스윕 값이 아닌 이유

`value`는 `"5 um"` 같은 물리량 문자열이거나, 비율이면 유한한 수입니다. 식(`"2 * w"`)이나
매개변수 이름(`"w"`)은 거부합니다. 리더는 매개변수의 값으로 식을 받지만, 점은 수 하나이고 식은
점을 다른 매개변수에 의존하게 만들기 때문입니다. 문자열은 리더가 물리량 문자열로 읽을 때 물리량
문자열입니다(`physmat.units.is_quantity_text`: 수, 공백 하나, 표기 표에 있는 단위). 그 밖의
문자열은 문자열로 쓴 수와 표에 없는 단위를 포함해 같은 문구로 거부합니다.

### `sweep_point`가 거부하는 것

아래 거부는 `sweep_point`가 직접 `DocumentError`로 냅니다. 리더에 묻기 전이며 `check` 값과
무관합니다.

| 요청 | 코드 | 경로 | 메시지 |
|---|---|---|---|
| `parameter`가 문자열이 아니거나 문서에서 아무것도 가리키지 않음 | `E-CONTRACT` | `parameter` | `'<path>' names no value of this document; a sweep names geometry.parameters.<name>.value or one quantity of a physics entry` |
| 매개변수의 `value`가 아닌 형상 경로(`.range`, `.kind`, 피처 좌표, `domain.zmax`) | `E-CONTRACT` | `parameter` | `'<path>' is not a value that can be swept; sweep the parameter that feeds it (geometry.parameters.<name>.value)` |
| `mesh`, `materials` 또는 다른 블록 아래의 경로 | `E-CONTRACT` | `parameter` | `only a geometry parameter or a physics quantity can be swept; '<path>' is neither` |
| 잎이 객체, 목록 또는 열거값(`type`)인 물리 경로 | `E-CONTRACT` | `parameter` | `'<path>' is not a single quantity` |
| `value`가 식이거나 매개변수 이름 | `E-VALUE-FORM` | `value` | `a sweep value is a quantity such as "5 um" (or a number for a ratio), not an expression` |
| `value`가 문자열도 유한한 수도 아님(`None`, 목록, `bool`, NaN, 무한대) | `E-VALUE-FORM` | `value` | `a sweep value is a quantity string or a number` |

물리 잎은 리더의 슬롯 표가 물리량으로, 또는 항목에 쓴 재료 물성으로 읽을 때 단일 물리량입니다.

### 리더가 정하는 것

나머지는 모두 리더가 정하며, 손으로 고친 문서에 주는 코드, 경로, 문구 그대로입니다.
`sweep_point`는 이 규칙을 하나도 갖고 있지 않습니다.

| 값 | 리더의 답 |
|---|---|
| 매개변수의 `range` 밖 | `geometry.parameters.<name>.value`에서 `E-DOMAIN` |
| 길이 매개변수나 단위가 있는 물리량에 단위 없는 수 | `E-UNIT-MISSING` |
| 비율 매개변수에 물리량 문자열 | `E-VALUE-FORM` |
| 다른 차원의 단위(길이에 `"5 K"`) | 그 잎에서 `E-UNIT-DIMENSION` |
| 두께를 0 이하로 만들거나, 상자를 뒤집거나, 선택을 비우거나, 고정 온도를 안쪽 면에 두는 값 | 리더나 종류가 내는 거부, 그 거부가 가리키는 경로 |

## `sweep_values(values, base=None)`

`sweep_values`는 목록이나 범위를 `sweep_point`가 받는 값으로 바꿉니다. 단위가 있으면 물리량 문자열
`"<수> <단위>"`, 없으면 `Decimal` 수입니다.

| `values` | 뜻 |
|---|---|
| `{"unit": "um", "values": [2, 5, "10.0"]}` | 태그된 배열: 수 또는 십진 리터럴, 단위는 한 번만 씀 |
| `[0.25, 0.5]` | 단순 목록: 비율이나 무차원량 |
| `{"unit": "um", "from": 2, "to": 10, "count": 5}` | 범위: 비율이면 단위를 생략할 수 있음 |

이 함수는 스윕하는 물리량을 모릅니다. 단위의 차원을 검사하지 않고(점을 읽을 때 리더가
검사합니다) 점의 개수에 한도를 두지 않습니다.

### 수 하나에 표기 하나

각 항목은 십진수로 읽습니다. 문자열은 그 리터럴로(물리량 문자열의 수 문법
`[+-]?digits[.digits][e[+-]digits]`), `Decimal`은 그대로, `int`는 정확히, `float`는 가장 짧은
`repr`로 읽으므로 `0.1`은 십진수 0.1을 뜻합니다. 그 십진수를 하나의 정규 표기로 쓰므로 `5`,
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

### 범위

점은 `i = 0 … count − 1`에 대해 `from + (to − from)·i/(count − 1)`이며, 십진 표기에서 정확한
유리수 연산으로 구합니다. 그래서 `0.1 … 0.3`의 세 점은 배정밀도의 `0.20000000000000004`가 아니라
`0.2`를 줍니다. `count`는 2 이상의 정수이고 `from`은 `to`와 다릅니다. 내려가는 범위는 준 순서대로
나옵니다.

두 끝은 받은 십진수 그대로입니다. 정확한 값의 유효 숫자가 12자리를 넘는 안쪽 점은 12자리로,
절반은 짝수 쪽으로 반올림합니다. `0 … 1`의 네 점은 `0`, `0.333333333333`, `0.666666666667`, `1`입니다.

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
- 단위가 없으면 기준값은 수이고, 맞는 항목은 작성된 그 수입니다.
- 중복은 기준값을 쓰기 전에 수치 동등으로 찾으므로, 기준값의 표기 때문에 같은 값이 두 번 생기지
  않습니다.

### `sweep_values`가 거부하는 것

`E-VALUE-FORM`의 `DocumentError`입니다.

| 입력 | 경로 | 메시지 |
|---|---|---|
| 빈 목록 | `values` | `sweep values need at least one value` |
| 수도 십진 리터럴도 아닌 항목(식, 물리량 문자열, `bool`) | `values[i]` | `values[2]: a number such as 2.5; the unit is written once, in "unit"` |
| 같은 수인 두 항목 | `values[j]`, 뒤의 것 | `values[1] and values[3] are the same value (5 um)` |
| `count`가 2 미만이거나 정수가 아니거나 `from`이 `to`와 같은 범위 | `values` | `a range needs from ≠ to and a count of at least 2` |
| `values`와 `from`/`to`/`count`를 함께 줌 | `values` | `give a list of values or a range, not both` |
| 유한하지 않은 수 | `values[i]` | `values[0] is not a finite number` |

범위의 끝이 수가 아니면 `values`에서 항목의 문구로 거부하며, 색인 자리에 `from`이나 `to`가
들어갑니다. 1e±1000을 넘는 끝도 그렇게 거부합니다. 그런 수는 문서에 없고, 범위의 정확한 연산은
그런 끝을 펼치지 않습니다. 다른 모양의 인자(목록도 객체도 아닌 것, 단위 표기가 아닌 `unit`)는
`TypeError`입니다.

## 한계

- **잎 하나.** 점은 값 하나를 바꿉니다. 두 물리량을 함께 스윕하거나 여러 잎이 담은 물리량을
  스윕하려면 그 잎들에 값을 주는 형상 매개변수를 씁니다.
- **중첩 객체의 잎은 안 됨.** 이름 아래 객체 안의 물리량, 예를 들어
  `physics.heat1.convection.right.heat_transfer_coefficient`는 아직 스윕할 수 없습니다. 그 객체는
  "is not a single quantity"이고 중첩 경로는 "names no value"입니다.
- **형상은 매개변수로만.** 피처 좌표, 영역 경계, 메시 크기, `materials`의 재료 물성은 스윕 경로가
  아닙니다.
- **유효성은 리더가 정함.** `sweep_point`는 요청을 검사하고 모델은 검사하지 않습니다. 단위, 범위,
  모든 기하학적 결과는 점을 읽을 때 검사합니다.
- **다중물리 문서**는 이 페이지의 테스트가 다루지 않습니다.

동작은
[`tests/simcase/test_sweep_point.py`](../../../../../../tests/simcase/test_sweep_point.py)가
검사합니다. 이 테스트는 각 점을 손으로 고친 같은 문서와 공개 리더를 통해 비교합니다.
