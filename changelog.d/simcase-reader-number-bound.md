# Fixed

## English

- `simcase`: reading a document no longer hangs or fails with a Python error on a number no double can hold. A bare number or an expression literal with a decimal exponent beyond 1000 on a geometry parameter or shape number, a ratio that is finite but fits no double, and a Python integer or decimal longer than 1000 characters are now `E-DOMAIN` at their path, decided before any exact conversion. No document that was read before reads differently. [Document format 0.3](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: 배정밀도에 담을 수 없는 수가 있는 문서를 읽을 때 멈추거나 Python 오류로 끝나지 않습니다. 형상 매개변수나 형상 수에서 십진 지수가 1000을 넘는 단위 없는 수와 식 안의 리터럴, 유한하지만 배정밀도에 담기지 않는 비율, 1000자를 넘는 Python 정수와 십진수는 이제 정확한 변환보다 먼저 그 경로의 `E-DOMAIN`으로 거부됩니다. 이전에 읽히던 문서는 똑같이 읽힙니다. [문서 형식 0.3](packages/simcase/document_format.md).
