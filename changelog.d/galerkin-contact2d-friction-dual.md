# Added

## English

- Frictional contact can now use dual contact multipliers (`multipliers="dual"`). On non-matching meshes this removes most of the spurious friction that appears before any sideways load, and the stick and slip zones come out closer to theory. The default and its results are unchanged. [Usage](docs/packages/galerkin/contact2d.md#dual-multipliers-for-friction).

## 한국어

- 마찰 접촉에 이중 접촉 승수(`multipliers="dual"`)를 쓸 수 있습니다. 메시가 서로 맞지 않을 때 옆 하중을 주기 전부터 생기던 가짜 마찰을 대부분 없애고, 점착·미끄럼 구역이 이론에 더 가깝게 나옵니다. 기본값과 그 결과는 그대로입니다. [사용법](packages/galerkin/contact2d.md#마찰의-이중-승수).
