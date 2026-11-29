# Fixed

## English

- `galerkin`: the 3D transient heat solve no longer stops partway through a long relaxation. After a 1 ms pulse on a geometric time grid to 1e5 s, the heat flows decay into the subnormal range. The free residual test then compared subnormal rounding against 1e-10 of a subnormal scale and failed with *transient heat solve failed the free residual tolerance on interval 92*. The scale now has the floor of the smallest normal double, as the steady 3D solve's has, so the threshold never falls below about 2.2e-318 W. Above that floor the test and every result are unchanged. [3D transient heat](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- `galerkin`: 3D 과도 열 해석이 긴 이완 도중 더는 멈추지 않습니다. 1 ms 펄스 뒤 1e5 s까지의 기하 시간 격자에서는 열 흐름이 부정규수 범위로 감쇠합니다. 그러면 자유 잔차 검사가 부정규수 반올림을 부정규수 척도의 1e-10과 비교해 *transient heat solve failed the free residual tolerance on interval 92*로 실패했습니다. 이제 그 척도의 하한은 3D 정상 해석처럼 가장 작은 정규 배정밀도 수이므로, 문턱값은 약 2.2e-318 W 아래로 내려가지 않습니다. 그 하한 위에서는 검사와 모든 결과가 그대로입니다. [3D 과도 열전달](packages/galerkin/transient_heat3d.md).
