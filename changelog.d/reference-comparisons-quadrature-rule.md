# Changed

## English

- Documentation: **same-discretization comparisons register the quadrature of non-polynomial integrands.** When an integrand is not a polynomial on the element (an axisymmetric 1/r hoop term, a curved-element map, a field-dependent coefficient), both sides solve the same discrete problem only with the same quadrature. The rule is now registered before any value, listed in `matched`, and the two sides' quadrature point arrays are compared before floors and values; differing point arrays make the comparison different-discretization (reported, not gated). Stored records of such integrands also record the rule. [Adding a case](docs/reference-comparisons.md#adding-a-case), [stored reference values](docs/stored-reference-values.md#layout-and-use).

## 한국어

- 문서: **같은 이산화 비교는 비다항 피적분의 구적 규칙을 등록합니다.** 피적분이 요소 위에서 다항식이 아니면(1/r 축대칭 둘레 항, 곡선 요소 사상, 해에 따라 변하는 계수) 두 쪽이 같은 구적을 써야만 같은 이산 문제를 풉니다. 이제 그 규칙을 값을 보기 전에 등록해 `matched`에 적고, 바닥값과 값보다 먼저 두 쪽의 구적 점 배열을 대조합니다. 점 배열이 다르면 다른 이산화 비교로 보고 기준 없이 보고합니다. 그런 피적분의 저장 기록도 규칙을 적습니다. [사례 추가](reference-comparisons.md#사례-추가), [저장 레퍼런스 값](stored-reference-values.md#배치와-사용).
