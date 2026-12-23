# Fixed

## English

- galerkin: **dual contact multipliers on a partly covered slave edge.** With `multipliers="dual"` the test functions of a slave edge that the master covers only in part are now built on the covered part. The whole-edge functions gave the far node a negative weight there, so an open gap counted as closed: a rigid cylinder whose polyline ended inside a slave edge gave several times the force, with extra active nodes, and no warning. [Dual multipliers](docs/packages/galerkin/contact2d.md#dual-multipliers-for-friction).

## 한국어

- galerkin: **일부만 덮인 slave 변의 이중 접촉 승수를 고쳤습니다.** `multipliers="dual"`에서 master가 일부만 덮는 slave 변의 시험 함수를 이제 덮인 부분에서 만듭니다. 변 전체의 함수는 그곳에서 먼 노드에 음의 가중치를 주어 열린 틈을 닫힌 것으로 셌습니다. 꺾은선이 slave 변 안에서 끝나는 강체 원통은 활성 노드가 늘어나며 힘이 몇 배로 틀렸고, 경고도 없었습니다. [이중 승수](packages/galerkin/contact2d.md#마찰의-이중-승수).
