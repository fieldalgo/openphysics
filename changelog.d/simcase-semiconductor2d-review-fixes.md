# Fixed

## English

- `simcase`: **`semiconductor.steady2d` refuses an empty voltage list.** A contact's `voltage` written as an empty list raised a bare `IndexError`; it is now refused with `E-VALUE-FORM` at the contact's `voltage` path.
- `simcase`: **`semiconductor.steady2d` no longer moves a contact to a whole side or drops a segment.** A boundary tag named `left`, `right`, `bottom` or `top` on a segment that is not exactly that whole side put the contact on the whole side (a pad on the n side at -0.6 V gave -8.19 A/m instead of -0.0425 A/m); a tag given to two segments kept only the last (21.44 A/m instead of 42.62). Both are now refused with `E-CONTACT-SPAN`, naming the segments.
- `simcase`: **`semiconductor.steady2d` refuses a floating semiconductor part.** A semiconductor region enclosed by insulator with no ohmic contact (a floating gate) gave an answer that depended on the bias path (the same final -1 V gave a channel surface potential between 0.176 and 0.318 V). A connected semiconductor part (across cell edges, not corners) that touches no ohmic contact is now refused with `E-CONTACT-MATERIAL`, naming its regions.

## 한국어

- `simcase`: **`semiconductor.steady2d`가 빈 전압 목록을 거부합니다.** 접촉의 `voltage`를 빈 목록으로 쓰면 그냥 `IndexError`가 났습니다. 이제 그 접촉의 `voltage` 경로에서 `E-VALUE-FORM`으로 거부합니다.
- `simcase`: **`semiconductor.steady2d`가 더 이상 접촉을 변 전체로 옮기거나 선분을 버리지 않습니다.** 정확히 그 변 전체가 아닌 선분에 `left`, `right`, `bottom`, `top`이라는 경계 태그를 주면 접촉이 변 전체에 놓였고(-0.6 V의 n쪽 패드가 -0.0425 A/m 대신 -8.19 A/m), 한 태그를 선분 둘에 주면 마지막 것만 남았습니다(42.62 대신 21.44 A/m). 이제 둘 다 선분 이름을 들어 `E-CONTACT-SPAN`으로 거부합니다.
- `simcase`: **`semiconductor.steady2d`가 떠 있는 반도체 부분을 거부합니다.** 절연체로 둘러싸이고 ohmic 접촉이 없는 반도체 영역(떠 있는 게이트)은 바이어스 경로에 따라 답이 달랐습니다(같은 최종 -1 V에서 채널 표면 전위가 0.176–0.318 V). 이제 ohmic 접촉에 닿지 않는 연결된 반도체 부분(모서리가 아니라 셀의 변으로 연결)을 그 영역 이름을 들어 `E-CONTACT-MATERIAL`로 거부합니다.
