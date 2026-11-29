# Added

## English

- `physmat`: **`physmat.units.exact_number(value)` gives the exact value of a decimal literal or a bare number, as the quantity reader reads it.** The power of ten is read on the text before any arithmetic, so no `Fraction` or `Decimal` of an oversized literal is built. It returns `None` when the value is far outside a double: a power of ten beyond ±1000, an integer over 1100 bits, or a non-finite float or `Decimal`. It raises `ValueError` for text that is not an ASCII decimal literal and `TypeError` for a bool or another type. It is the quantity reader's own literal reader made public, for readers in other packages. [Units](docs/packages/physmat/units.md#python-api).

## 한국어

- `physmat`: **`physmat.units.exact_number(value)`가 십진 리터럴이나 맨 숫자의 정확한 값을 물리량 읽기와 같게 줍니다.** 10의 거듭제곱을 계산 전에 글에서 읽으므로 너무 큰 리터럴의 `Fraction`이나 `Decimal`을 만들지 않습니다. 값이 double 범위를 한참 벗어나면(10의 거듭제곱이 ±1000 밖, 1100비트를 넘는 정수, 유한하지 않은 float나 `Decimal`) `None`을 돌려줍니다. ASCII 십진 리터럴이 아닌 글에는 `ValueError`, bool이나 다른 형에는 `TypeError`를 일으킵니다. 물리량 읽기 자신의 리터럴 읽기를 다른 패키지의 읽기가 쓰도록 공개한 것입니다. [단위](packages/physmat/units.md#python-api).
