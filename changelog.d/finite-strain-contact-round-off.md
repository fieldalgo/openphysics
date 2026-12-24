# Fixed

## English

- `galerkin`: **finite-strain 2D contact no longer stops with `ContactConvergenceError` when it has converged and a stiff body travels.** Of 60 random cylinders on blocks 22 stopped and now answer; a flat contact of a much stiffer body under a very small press now answers without friction and can still be refused with it. Every path that answered before gives the same bits. [2D contact](docs/packages/galerkin/contact2d.md#a-body-that-travels).

## 한국어

- `galerkin`: **유한 변형 2D 접촉이, 이미 수렴했는데도 단단한 물체가 이동할 때 `ContactConvergenceError`로 멈추던 일이 없어졌습니다.** 무작위 원통과 블록 60개 가운데 22개가 멈췄고 이제 답합니다. 훨씬 단단한 물체의 평평한 접촉을 아주 조금 눌러도 마찰이 없으면 이제 답하고, 마찰이 있으면 여전히 거부될 수 있습니다. 전에 답하던 경로는 비트까지 같습니다. [2D 접촉](packages/galerkin/contact2d.md#이동하는-물체).
