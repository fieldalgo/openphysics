# Fixed

## English

- `simcase`, `physmat`: **a version 1 geometry literal written as text with more than 4,300 digits before or after its point is refused at once.** `physmat.units.exact_number` read such a text in full, so a 320,002-character `xmax` ("0.111…") took 171 s on `/api/model3d/check`. Before `exact_number`, Python's integer conversion stopped it with a 500. It now raises `LiteralTooLong` (a `ValueError`, with the counts and not the text), and the geometry reader refuses it `E-DOMAIN` *a number with 320,000 digits after its point; at most 4,300 are read on each side*. 4,300 is the count read before, so no literal that was read is refused. `MAX_LITERAL_DIGITS` and `LiteralTooLong` are new in `physmat.units`. [Documentation](docs/packages/physmat/units.md).

## 한국어

- `simcase`, `physmat`: **소수점 앞이나 뒤의 숫자가 4,300개를 넘는 글로 쓴 버전 1 형상 리터럴을 바로 거부합니다.** `physmat.units.exact_number`가 이런 글을 끝까지 읽어서, 320,002자의 `xmax`("0.111…")가 `/api/model3d/check`에서 171초 걸렸습니다. `exact_number` 전에는 Python의 정수 변환이 500으로 멈췄습니다. 이제 `LiteralTooLong`(글이 아니라 개수를 담은 `ValueError`)을 일으키고, 형상 읽기는 `E-DOMAIN` *a number with 320,000 digits after its point; at most 4,300 are read on each side*로 거부합니다. 4,300은 전에 읽던 개수이므로 읽던 리터럴은 하나도 거부하지 않습니다. `physmat.units`에 `MAX_LITERAL_DIGITS`와 `LiteralTooLong`이 새로 생겼습니다. [문서](packages/physmat/units.md).
