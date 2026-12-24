# Changed

## English

- `galerkin`, `simcase`: **the large-deflection check of a 3D elastic solve that iterates stops its second iteration at a relative residual of 1e-5.** With `preconditioner: "amg"` the check of a bent cantilever plate of 299,538 unknowns takes 15 to 16 s instead of 89 to 91. The displacements and stresses keep their bits, and the estimated ratio moves by less than 1e-4. [Details](docs/packages/galerkin/large_deflection.md#inside-the-solve).

## 한국어

- `galerkin`, `simcase`: **반복으로 푸는 3D 탄성의 큰 처짐 확인이 두 번째 반복을 상대 잔차 1e-5에서 멈춥니다.** `preconditioner: "amg"`로 푼 미지수 299,538개의 휜 외팔 판에서 이 확인이 89-91초에서 15-16초로 줄었습니다. 변위와 응력은 비트까지 그대로이고, 추정한 비는 1e-4 안에서만 달라집니다. [자세히](packages/galerkin/large_deflection.md#풀이-안에서-추정하기).
