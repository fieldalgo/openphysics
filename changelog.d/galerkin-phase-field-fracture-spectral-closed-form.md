# Changed

## English

- `galerkin`: the spectral split of `galerkin.phase_field_fracture2d` writes the positive part of the strain and
  its derivative in closed form for the 2x2 strain instead of three-operand `einsum` products: about 13 times
  faster per call at 200,704 triangles, the values identical bit for bit to the earlier form in the checks
  (random strains of every sign pattern, nearly equal eigenvalues, the sign boundary, zero strain).
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#cost-and-practical-size).

## 한국어

- `galerkin`: `galerkin.phase_field_fracture2d`의 스펙트럼 분리가 변형률의 양의 부분과 그 미분을 세 항 `einsum` 곱
  대신 2x2 변형률의 닫힌 꼴로 계산합니다. 200,704 삼각형에서 호출당 약 13배 빠르고, 확인한 경우(모든 부호 조합의 무작위
  변형률, 고유값이 거의 같은 경우, 부호 경계, 0 변형률)에서 값이 이전 꼴과 비트 단위로 같습니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md#비용과-현실적인-크기).
