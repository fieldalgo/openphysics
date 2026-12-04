# Fixed

## English

- `galerkin`: the 3D transient heat solve no longer stops partway through a long relaxation of an ordinary model. After a 1 ms pulse on a geometric time grid to 1e5 s, the heat flows decay into the subnormal range. The free residual test then compared subnormal rounding against 1e-10 of a subnormal scale and failed with *transient heat solve failed the free residual tolerance on interval 92*. The scale now has the floor of the smallest normal double, as the steady 3D solve's has, so the threshold never falls below about 2.2e-318 W. Above that floor the test and every result are unchanged. A much stiffer or larger model, with stiffness entries above roughly 1e5 W/K (such as a 10 km block of k = 400 W/(m K) on a coarse mesh), can still stop the same way late in a relaxation. [3D transient heat](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- `galerkin`: 3D 과도 열 해석이 보통 모델의 긴 이완 도중 더는 멈추지 않습니다. 1 ms 펄스 뒤 1e5 s까지의 기하 시간 격자에서는 열 흐름이 부정규수 범위로 감쇠합니다. 그러면 자유 잔차 검사가 부정규수 반올림을 부정규수 척도의 1e-10과 비교해 *transient heat solve failed the free residual tolerance on interval 92*로 실패했습니다. 이제 그 척도의 하한은 3D 정상 해석처럼 가장 작은 정규 배정밀도 수이므로, 문턱값은 약 2.2e-318 W 아래로 내려가지 않습니다. 그 하한 위에서는 검사와 모든 결과가 그대로입니다. 강성 항목이 대략 1e5 W/K를 넘는, 강성이 훨씬 크거나 큰 모델(성긴 메시의 k = 400 W/(m K), 10 km 블록 등)은 이완 후반에 여전히 같은 식으로 멈출 수 있습니다. [3D 과도 열전달](packages/galerkin/transient_heat3d.md).
