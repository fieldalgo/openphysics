# Fixed

## English

- `simcase`: **A quantity string with more than 4,300 digits before or after its point is refused instead of converted.** `"0.<320,000 digits> um"` on a geometry parameter, a mesh size or a physics quantity was read; `Document.from_dict` took seconds and Studio's 3D check grew with the square of the length (half a minute at 80,000 digits), and `"<320,000 digits> um"` was refused in a message that repeated all of it. It is `E-DOMAIN` at its path, named by its counts ("a number with 320,000 digits after its point; at most 4,300 are read on each side"), and the text is never converted. A quantity string of up to 4,300 digits a side reads as before.

## 한국어

- `simcase`: **소수점 앞이나 뒤가 4,300자리를 넘는 수량 문자열은 변환하지 않고 거부합니다.** 지오메트리 매개변수, 메시 크기, 물리량에 쓴 `"0.<숫자 320,000개> um"`는 읽혔고, `Document.from_dict`는 몇 초가 걸렸으며 Studio의 3D 검사는 길이의 제곱으로 느려졌습니다(80,000자리에서 30초가량). `"<숫자 320,000개> um"`는 글 전체를 되풀이하는 메시지로 거부되었습니다. 이제 그 경로에서 자릿수만 밝힌 `E-DOMAIN`("a number with 320,000 digits after its point; at most 4,300 are read on each side")이며 글은 변환되지 않습니다. 한쪽이 4,300자리 이하인 수량 문자열은 이전처럼 읽힙니다.
