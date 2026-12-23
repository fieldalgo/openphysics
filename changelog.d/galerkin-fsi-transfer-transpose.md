# Changed

## English

- `galerkin`: **the 2D FSI solvers load the solid through the transpose of the velocity transfer.** The fluid gets the solid's interface vertex values, and their mean at the midpoints of its straight interface edges. The fluid's force now reaches the solid through the transpose of that transfer: each midpoint force goes half to each end vertex, and the solid's own edge midpoints get no fluid load. The transfer is therefore energy consistent and does no work of its own. The earlier transfer loaded the solid's midpoints. Below a critical time step it made the transient coupling's energy grow without work from outside (E at Δt 0.00125 reached about 290 times its start energy). Results change at the level of the interface load distribution. [2D FSI](docs/packages/galerkin/fsi.md#transient-coupling).

## 한국어

- `galerkin`: **2D FSI 풀이기가 속도 전달의 전치를 거쳐 고체에 하중을 겁니다.** 유체는 고체의 경계면 꼭짓점 값을 받고, 직선 경계면 변의 중점에서는 그 평균을 받습니다. 이제 유체의 힘은 그 전달의 전치를 거쳐 고체에 걸립니다. 중점 힘은 양 끝 꼭짓점에 반씩 가고, 고체 자신의 변 중점에는 유체 하중이 걸리지 않습니다. 그래서 전달은 에너지 일관이고, 전달 자체는 일을 하지 않습니다. 이전 전달은 고체의 중점에 하중을 걸었습니다. 그래서 임계 시간 간격보다 작으면 밖에서 일이 들어오지 않는데도 비정상 연성의 에너지가 커졌습니다(Δt 0.00125의 E에서 시작 에너지의 약 290배). 결과는 경계면 하중 분포 수준에서 달라집니다. [2D FSI](packages/galerkin/fsi.md#비정상-연성).
