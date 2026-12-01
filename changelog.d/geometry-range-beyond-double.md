# Fixed

## English

- `simcase`: **a version 1 geometry parameter whose value, or a range bound, is beyond a double is refused before its range refusal is printed.** A ratio built by an expression (for example a product of a thousand `1e1000` factors) made the range refusal format the value through `Decimal`, which cost seconds and, past 1e999999, ended in a bare `decimal.Overflow` (Studio answered 500). Such a value is now refused at its path, *value is far outside the range of a double; no value can be stored.*, the quantity reader's words. `1e400` or `1e1000` with a range gets the same words; before, they were printed as *value 1e+400 is outside its range*. Values a double holds keep their words.

## 한국어

- `simcase`: **값이나 범위 한계가 double 범위를 넘는 버전 1 형상 매개변수를, 범위 거부를 출력하기 전에 거부합니다.** 식으로 만든 비율(예: `1e1000` 천 개의 곱)이 있으면 범위 거부가 값을 `Decimal`로 출력하느라 몇 초가 걸렸고, 1e999999를 넘으면 `decimal.Overflow`로 끝났습니다(Studio는 500). 이제 이런 값은 그 경로에서 물리량 읽기의 말로 거부합니다: *value is far outside the range of a double; no value can be stored.* 범위가 있는 `1e400`이나 `1e1000`도 같은 말을 받습니다(전에는 *value 1e+400 is outside its range*). double이 담을 수 있는 값의 문구는 그대로입니다.
