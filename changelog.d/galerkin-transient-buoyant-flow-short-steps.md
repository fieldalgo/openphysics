# Changed

## English

- `galerkin`: **the transient buoyant flow engine's resolution warning says its number needs a developed velocity.** "rounding limits the resolution" states eps T0 / dT; in time that is relative to a velocity that has had time to develop. Over the first very short steps the velocity is still tiny and its relative error can be far larger (water at 300 K, 1e-9 K, steps of 1e-4 of the diffusion time: 4.3e-2 against 5.7e-5 stated). The warning and the page now say so. [Transient buoyant flow in 2D](docs/packages/galerkin/transient_buoyant_flow.md).

## 한국어

- `galerkin`: **과도 부력 유동 엔진의 분해능 경고가 그 수에는 발달한 속도가 필요하다고 알립니다.** "rounding limits the resolution"은 eps T0 / dT를 밝힙니다; 시간 속에서 이는 발달할 시간이 있었던 속도에 대한 것입니다. 처음의 아주 짧은 걸음 동안에는 속도가 아직 매우 작아 상대 오차가 훨씬 클 수 있습니다(300 K의 물, 1e-9 K, 확산 시간의 1e-4인 걸음: 밝힌 5.7e-5에 대해 4.3e-2). 경고와 문서가 이제 그렇게 알립니다. [2D 과도 부력 유동](packages/galerkin/transient_buoyant_flow.md).
