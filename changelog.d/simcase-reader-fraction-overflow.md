# Fixed

## English

- `simcase` reports `E-DOMAIN` at the input path when a Python `Fraction` passed to `Document.from_dict` is too large in magnitude to convert to a double. This also covers fractions used as parameter range endpoints.

## 한국어

- `simcase`의 `Document.from_dict`에 절댓값이 너무 커서 배정밀도 실수로 변환할 수 없는 파이썬 `Fraction`을 주면 해당 입력 경로에 `E-DOMAIN`을 보고합니다. 매개변수 범위의 끝값으로 지정한 분수에도 적용됩니다.
