# Added

## English

- `galerkin`: **the driven Maxwell solve with a perfectly matched layer has an iterative option, `solver="gmres"`, for orders 1 and 2.** It was refused before. GMRES is preconditioned by a sweep over slabs of the mesh and needs no optional package. An open cube of 192,432 unknowns takes 81 s and 2.0 GiB instead of 521 s and 10.7 GiB with the direct solve (one thread), and one of 690,272 unknowns 447 s and 8.3 GiB; a long narrow guide stays faster with the direct solve. Registered before the code: fields agree with the direct solve to 1.7e-11, with at most 23 iterations. A small residual does not bound the error near a resonance, so the error is estimated and such a call is refused by name, good answers included. **Registered, not met:** at order 2 without a layer the iterations grew 1.57 times per halving of the mesh (gate 1.5), so that call stays refused. The default stays `solver="direct"`; it and the order-1 option without a layer give the same bytes as before. [Iterative solve with a layer](docs/packages/galerkin/maxwell3d.md#iterative-solve-with-a-layer).

## 한국어

- `galerkin`: **완전 정합층이 있는 구동 Maxwell 풀이에 1차와 2차 모두 반복 옵션 `solver="gmres"`가 생겼습니다.** 전에는 거부했습니다. 메시를 판으로 잘라 차례로 푸는 전처리를 GMRES에 쓰며, 추가 패키지가 필요 없습니다. 미지수 192,432개인 열린 정육면체를 직접 풀이의 521 s·10.7 GiB 대신 81 s·2.0 GiB에(1스레드), 690,272개인 것을 447 s·8.3 GiB에 풉니다. 길고 가는 도파관은 직접 풀이가 더 빠릅니다. 코드보다 먼저 등록한 기준대로 장이 직접 풀이와 1.7e-11 안에서 일치하고, 반복은 23회 이하입니다. 공진 근처에서는 잔차가 작아도 오차가 작다고 할 수 없으므로 오차를 추정해 이유를 밝히고 거부하며, 좋은 답도 거부될 수 있습니다. **등록, 미충족:** 층 없는 2차에서는 메시를 반으로 줄일 때 반복이 1.57배 늘어(기준 1.5) 계속 거부합니다. 기본값은 계속 `solver="direct"`이며, 직접 풀이와 층 없는 1차 옵션의 결과는 전과 바이트까지 같습니다. [층이 있을 때의 반복 풀이](packages/galerkin/maxwell3d.md#층이-있을-때의-반복-풀이).
