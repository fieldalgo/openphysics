# Fixed

## English

- `galerkin`: **finite-strain 2D contact no longer stops with `ContactConvergenceError` when it has converged and a stiff body travels.** Of 60 random cylinders on blocks 22 stopped; all answer now. Every path that answered before gives the same bits. [2D contact](docs/packages/galerkin/contact2d.md#a-body-that-travels).

## 한국어

- `galerkin`: **유한 변형 2D 접촉이, 이미 수렴했는데도 단단한 물체가 이동할 때 `ContactConvergenceError`로 멈추던 일이 없어졌습니다.** 무작위 원통과 블록 60개 가운데 22개가 멈췄는데 이제 모두 답합니다. 전에 답하던 경로는 비트까지 같습니다. [2D 접촉](packages/galerkin/contact2d.md#이동하는-물체).
