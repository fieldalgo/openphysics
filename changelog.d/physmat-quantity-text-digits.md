# Fixed

## English

- `physmat`: **A quantity text is held to the digit bound of a bare number text.** `units.convert`, `length_to_pm` and the array readers built the exact value of the number part of `"<number> <unit>"` whatever its length, so `"0.<320,000 digits> um"` was converted in full and a refusal repeated the whole text. A number part with more than `MAX_LITERAL_DIGITS` (4,300) digits before or after its point is now `E-DOMAIN`, checked before the number is converted and before the unit is looked up: "a number with 4,301 digits after its point; at most 4,300 are read on each side". A text of more than 4,300 digits a side that read before is refused; a wrong unit behind such a number is no longer what the refusal names.

## 한국어

- `physmat`: **수량 글에도 단위 없는 숫자 글과 같은 자릿수 한도가 적용됩니다.** `units.convert`, `length_to_pm`, 배열 리더는 `"<숫자> <단위>"`의 숫자 부분을 길이에 상관없이 정확한 값으로 만들었기 때문에 `"0.<숫자 320,000개> um"`가 끝까지 변환되었고, 거부 메시지는 글 전체를 되풀이했습니다. 이제 숫자 부분의 소수점 앞이나 뒤가 `MAX_LITERAL_DIGITS`(4,300)자리를 넘으면 숫자를 변환하고 단위를 찾기 전에 `E-DOMAIN`입니다: "a number with 4,301 digits after its point; at most 4,300 are read on each side". 한쪽이 4,300자리를 넘으면서 전에는 읽히던 글은 거부되며, 그런 숫자 뒤의 잘못된 단위는 더 이상 거부 사유로 나오지 않습니다.
