# Fixed

## English

- `galerkin`, `simcase`: **an adaptive 2D species run no longer stands still where a source or a flux switches on.** Without `breakpoint_times` the steps could stay at about 1e-11 s for good, without a word: each step changed the concentration by less than Newton's tolerance beside a large value elsewhere and was returned unsolved, while its error estimate kept the next step as short. After 20 such steps in a row, with more than 100,000 to go, every step is now solved. Other runs keep their bits. [2D species transport](docs/packages/galerkin/species_transport.md).

## 한국어

- `galerkin`, `simcase`: **적응 걸음의 2D 화학종 해석이 원천이나 유속이 켜지는 곳에서 멈춰 서지 않습니다.** `breakpoint_times`가 없으면 걸음이 말없이 1e-11 s쯤에 머물 수 있었습니다. 다른 곳의 큰 농도에 비해 한 걸음의 변화가 Newton의 허용오차보다 작아 풀지 않고 돌려주는데, 오차 어림은 다음 걸음을 그대로 짧게 묶었습니다. 이제 그런 걸음이 20번 잇달고 100,000번 넘게 남으면 그 뒤로 모든 걸음을 풉니다. 다른 해석은 비트까지 같습니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
