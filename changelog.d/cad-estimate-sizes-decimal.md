# Fixed

## English

- `simcase` Studio CAD: `POST /api/model3d/cad/estimate-sizes` (Studio's "Compare with twice the size") refused every
  size written with a decimal point, such as 2.5 or 0.75, with `CAD_SCHEMA` at `/h_list`: the request reader keeps such
  a number as a decimal, and the route took only whole and floating-point numbers. A finite decimal is now taken as its
  floating-point value, as the other CAD routes take a size. Booleans, strings, sizes that are not positive or not
  finite as a floating-point number, and lists of another length are refused as before.

## 한국어

- `simcase` Studio CAD: `POST /api/model3d/cad/estimate-sizes`(Studio의 "두 배 크기와 비교")는 2.5나 0.75처럼 소수점이
  있는 크기를 모두 `/h_list`의 `CAD_SCHEMA`로 거절했습니다. 요청 판독기는 그런 수를 십진수로 두는데, 이 경로는 정수와
  부동소수점 수만 받았습니다. 이제 유한한 십진수는 다른 CAD 경로가 크기를 받듯이 그 부동소수점 값으로 받습니다. 불리언,
  문자열, 양수가 아니거나 부동소수점 수로 유한하지 않은 크기, 길이가 다른 목록은 전처럼 거절합니다.
