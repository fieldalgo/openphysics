# Fixed

## English

- `simcase.geometry_velocity.exact_complex` reports invalid numeric offsets and perturbation overflow at `offset` with a diagnostic code. It checks a Decimal's exponent before expanding it into a fraction.

## 한국어

- `simcase.geometry_velocity.exact_complex`가 잘못된 수치 변화량과 형상 계산 중 오버플로를 `offset`에서 진단 코드로 알립니다. Decimal을 분수로 바꾸기 전에 지수를 검사합니다.
