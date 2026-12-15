# Added

## English

- `galerkin`: **a transfer plan locates once and moves many fields.** `galerkin.coupling.transfer3d.plan_transfer` locates a target mesh's nodes and quadrature points in a source mesh and returns a `TransferPlan`, whose `interpolate` and `conserve` move fields without searching again (`moves=` limits a plan to one kind, which then refuses as its one-shot function does), bit for bit as `interpolate_p1` and `transfer_conservative` do ([coupling layer](docs/packages/galerkin/coupling.md#transfer-between-tetrahedral-meshes)). A refused conservative transfer now lists every quadrature point beyond the limit; before, a target of more than 16,384 tetrahedra listed only those of the first block that had one.

## 한국어

- `galerkin`: **전달 계획은 한 번 찾고 여러 장을 옮깁니다.** `galerkin.coupling.transfer3d.plan_transfer`가 대상 메시의 절점과 구적점을 원본 메시에서 찾아 `TransferPlan`을 돌려주고(`moves=`로 한 종류만 찾으면 그 한 번 쓰는 함수와 같게 거부합니다), 그 `interpolate`와 `conserve`는 다시 찾지 않고 `interpolate_p1`, `transfer_conservative`와 비트까지 같게 장을 옮깁니다([연성 층](packages/galerkin/coupling.md#사면체-메시-사이-전달)). 거부된 보존 전달은 이제 한도를 넘는 구적점을 모두 적습니다. 전에는 사면체가 16,384개를 넘는 대상에서 그런 점이 있는 첫 블록의 것만 적었습니다.
