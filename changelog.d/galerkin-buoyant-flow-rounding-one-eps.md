# Fixed

## English

- `galerkin`: **the buoyant flow engines take the rows' rounding as 1 eps of their terms, not 4.** A stalled residual is 0.1 to 0.3 eps of its terms; with 4 eps a slow Newton phase at a few eps counted as rounding. In `galerkin.transient_buoyant_flow`, an air square heated through a wall by a flux at 3e-12 K difference (Ra 1e5, dt 100 s) stopped its first step at 2.7 eps, 1.0 off the same run at 0 K; it is now 5.4e-2 off. A stop above 0.5 eps is reported in the resolution warning as above rounding. Other runs are bit-identical. [Transient buoyant flow in 2D](docs/packages/galerkin/transient_buoyant_flow.md).

## 한국어

- `galerkin`: **부력 유동 엔진이 행의 반올림을 그 항들의 4 eps가 아니라 1 eps로 잡습니다.** 멈춘 잔차는 그 항들의 0.1~0.3 eps이며, 4 eps이면 몇 eps에서 느린 Newton 단계가 반올림으로 읽혔습니다. `galerkin.transient_buoyant_flow`에서 3e-12 K 차이의 열유속으로 벽을 데운 공기 정사각형(Ra 1e5, dt 100 s)은 첫 단계를 2.7 eps에서 멈춰 0 K의 같은 풀이와 1.0 달랐고, 이제 5.4e-2 다릅니다. 0.5 eps 위의 멈춤은 분해능 경고에서 반올림 위로 알립니다. 다른 풀이는 비트 단위로 같습니다. [2D 과도 부력 유동](packages/galerkin/transient_buoyant_flow.md).
