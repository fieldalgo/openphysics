# Fixed

## English

- `simcase`: **A geometry parameter that fits no double is refused instead of raising.** A `ratio` of about 1.8e308 or more (`2**1024`, `1e400`, `"2 * 1e308"`), a `length` expression of that many metres (`"1e400 * L0"`) or a `range` end written as such an integer raised a bare `OverflowError` out of `Document.from_dict`, and Studio's `/api/model3d/check` and `/api/model3d/run` answered 500. They are `E-DOMAIN` at `geometry.parameters.<name>.value` ("the value is beyond the largest double (about 1.8e308)") or at `geometry.parameters.<name>.range[<i>]` ("the range end is beyond …"); the check answers `ok: false` with that refusal and the run answers 400. Every parameter that was read is read as before, including the values that round to the largest double. This holds for integers of up to 4,300 digits: a longer one (`10**4300` and up) raises `ValueError` as it does anywhere in a document, before and after.

## 한국어

- `simcase`: **double에 담기지 않는 지오메트리 매개변수는 예외 대신 거부됩니다.** 약 1.8e308 이상인 `ratio`(`2**1024`, `1e400`, `"2 * 1e308"`), 그만큼의 미터가 되는 `length` 식(`"1e400 * L0"`), 그런 정수로 적은 `range` 끝값은 `Document.from_dict`에서 `OverflowError`가 그대로 나왔고 Studio의 `/api/model3d/check`와 `/api/model3d/run`은 500으로 답했습니다. 이제 `geometry.parameters.<name>.value`("the value is beyond the largest double (about 1.8e308)") 또는 `geometry.parameters.<name>.range[<i>]`("the range end is beyond …")의 `E-DOMAIN`이며, check는 그 거부를 담아 `ok: false`로, run은 400으로 답합니다. 지금까지 읽히던 매개변수는 가장 큰 double로 반올림되는 값을 포함해 그대로 읽힙니다. 이 거부는 4,300자리까지의 정수에 해당합니다. 그보다 긴 정수(`10**4300` 이상)는 문서의 어느 자리에서나 그렇듯 이전과 마찬가지로 `ValueError`가 납니다.
