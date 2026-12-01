# Changed

## English

- `physmat`: **the documentation of `units.exact_number` says that its digit bound covers text only.** A Python `Decimal` is bounded on its power of ten alone, as `Fraction` read one before, so a `Decimal` of many digits is read in full. A JSON request never passes one. No behaviour changes. [Documentation](docs/packages/physmat/units.md).

## 한국어

- `physmat`: **`units.exact_number` 문서가 숫자 한도는 글에만 적용된다고 말합니다.** Python `Decimal`은 전에 `Fraction`이 읽던 대로 10의 거듭제곱만 제한하므로, 숫자가 많은 `Decimal`은 끝까지 읽습니다. JSON 요청은 이런 값을 넘기지 않습니다. 동작은 바뀌지 않습니다. [문서](packages/physmat/units.md).
