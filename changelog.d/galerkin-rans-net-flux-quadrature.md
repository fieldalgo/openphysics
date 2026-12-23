# Fixed

## English

- `galerkin`: **RANS no longer refuses a balanced inflow and outflow whose profile is not a polynomial.** The net-flux check under the pressure gauge integrates the given velocity data by 5-point Gauss quadrature, and refused the same 1/7-power or tabulated profile at both ends when the two ends had different numbers of edges (8 and 12): the net flux was the quadrature's error, 1e-4 of 1.75. Its tolerance now includes the difference of the 5-point and the 3-point integrals; a profile 1 % short is still refused. [2D RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: **RANS가 다항식이 아닌 단면으로 균형 잡힌 유입과 유출을 더는 거부하지 않습니다.** 압력 기준 아래의 순 유량 검사는 주어진 속도 자료를 5점 Gauss로 적분합니다. 그래서 양 끝의 변 수가 다르면(8과 12) 양 끝에 같은 1/7승 단면이나 표 단면을 주어도 거부했습니다. 그 순 유량은 적분 오차(1.75 중 1e-4)였습니다. 이제 허용치에 5점과 3점 적분의 차이를 넣습니다. 1 % 모자란 단면은 여전히 거부합니다. [2D RANS](packages/galerkin/rans.md).
