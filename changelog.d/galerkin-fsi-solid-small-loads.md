# Fixed

## English

- `galerkin.fsi`: **a very small load moves the large-deformation solid.** The static and dynamic St. Venant–Kirchhoff solves accepted their start when the load was below the rounding level of the residual, and returned zero displacement without an error: a steel cantilever of 3 µm or less under its own weight, or, in the dynamic solve, a 1 m one at 1e-6 of its weight. They now stop at that level only after a Newton step, and the strain is formed from the displacement gradient, which keeps strains below machine precision. The answer per load is the same down to 1e-24 of the load. The tolerances are unchanged. Other results of the tests move by at most 5.9e-12 relative, and coupled FSI1 results by 1.4e-13. [Validation](docs/packages/galerkin/fsi.md#validation).

## 한국어

- `galerkin.fsi`: **아주 작은 하중에도 대변형 고체가 움직입니다.** 정적·동적 St. Venant–Kirchhoff 풀이는 하중이 잔차의 반올림 수준보다 작으면 출발값을 그대로 받아들여, 오류 없이 변위 0을 돌려줬습니다. 자중을 받는 3 µm 이하 강철 외팔보나, 동적 풀이에서 자중의 1e-6배를 받는 1 m 외팔보가 그 예입니다. 이제 이 수준에서는 Newton을 한 번 이상 한 뒤에만 멈추고, 변형률을 변위 기울기로 계산해 기계 정밀도보다 작은 변형률도 지킵니다. 하중으로 나눈 답은 하중의 1e-24배까지 같습니다. 허용 오차는 그대로입니다. 시험의 다른 결과는 상대 5.9e-12 이하, 연성 FSI1 결과는 1.4e-13 이하로 바뀝니다. [검증](packages/galerkin/fsi.md#검증).
