# Fixed

## English

- `simcase`: **a version 1 geometry parameter whose value is far beyond its range, or a Python integer too long to print, is refused in words instead of failing.** A ratio parameter with a `range` and a value such as `1e400` or `1e1000` ended in a bare `OverflowError` (Studio answered 500), because the range refusal printed the value as a float. It now prints it to 17 significant digits, *value 1e+400 is outside its range [0.0, 1.0]*. Values a float can hold keep their words. A bare Python integer such as `10**5000` as a shape number raised a `ValueError` when its refusal printed its digits; it is now refused by its size, *an integer of 16610 bits is far outside the pm grid*. A `Decimal` in that refusal is shown as its number text (`1E+1001`, was `Decimal('1E+1001')`).

## 한국어

- `simcase`: **값이 범위를 한참 넘는 버전 1 형상 매개변수나, 출력하기에 너무 긴 Python 정수를 실패하지 않고 말로 거부합니다.** `range`가 있는 비율 매개변수의 값이 `1e400`이나 `1e1000`이면, 범위 거부가 값을 float로 출력하느라 `OverflowError`로 끝났습니다(Studio는 500). 이제 유효숫자 17자리로 출력합니다: *value 1e+400 is outside its range [0.0, 1.0]*. float가 담을 수 있는 값의 문구는 그대로입니다. 형상 숫자로 쓴 `10**5000` 같은 Python 정수는 거부 문구가 그 숫자를 출력할 때 `ValueError`를 냈습니다. 이제 크기로 거부합니다: *an integer of 16610 bits is far outside the pm grid*. 이 거부의 `Decimal`은 숫자 글로 보입니다(`1E+1001`, 전에는 `Decimal('1E+1001')`).
