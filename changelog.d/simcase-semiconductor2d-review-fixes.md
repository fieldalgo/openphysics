# Fixed

## English

- `simcase`: **`semiconductor.steady2d` refuses an empty voltage list.** A contact's `voltage` written as an empty list raised a bare `IndexError`; it is now refused with `E-VALUE-FORM` at the contact's `voltage` path.

## 한국어

- `simcase`: **`semiconductor.steady2d`가 빈 전압 목록을 거부합니다.** 접촉의 `voltage`를 빈 목록으로 쓰면 그냥 `IndexError`가 났습니다. 이제 그 접촉의 `voltage` 경로에서 `E-VALUE-FORM`으로 거부합니다.
