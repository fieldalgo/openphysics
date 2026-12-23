# Fixed

## English

- `galerkin.phase_change`: the review's three fixes, in the region solve (`solve_phase_change_heat_regions`) as in the one-material solve. A step may take 1000 Newton iterations plus 8 per free node, where 50 stopped steps that were still converging (an ice block in two regions stopped in its first step). A step converges only when its own heat balance also holds; a step that started converged by its residual alone failed the check, as in a two-layer run toward steady state at -5.3e-9 against 1e-10. An edge listed twice for a flux or convection is refused instead of being loaded twice. The reason texts print plain numbers. The kind's mushy D8 strip in 200 steps now converges and keeps its heat to 2.3e-13 (post hoc). The engine page's earlier cause of the Newton failures, that nearly every node crosses the melting range in one step, is corrected: the failures were the cap ([details](docs/packages/galerkin/phase_change.md#the-conduction-sum-and-the-newton-failures)).

## 한국어

- `galerkin.phase_change`: 검토의 세 고침을 한 재료 풀이와 같이 영역 풀이(`solve_phase_change_heat_regions`)에도 적용합니다. 한 단계는 Newton 반복 1000회에 자유 노드마다 8회를 더해 돌 수 있으며, 예전 50회는 아직 수렴하던 단계를 멈췄습니다(두 영역으로 나눈 얼음 블록이 첫 단계에서 멈춤). 단계는 자신의 열수지도 맞을 때만 수렴합니다. 잔차로만 수렴한 채 시작한 단계는 검사에서 실패했습니다. 정상 상태로 가는 두 층 실행의 경우 1e-10 대신 -5.3e-9였습니다. 열유속이나 대류에 두 번 나온 변은 두 번 적재하지 않고 거부합니다. 이유 문장은 보통의 숫자를 보여 줍니다. 종류의 혼합 D8 띠 200걸음은 이제 수렴하고 열을 2.3e-13까지 지킵니다(사후). 엔진 문서에 있던 Newton 실패의 원인 설명(거의 모든 노드가 한 걸음에 녹는 범위를 지난다)은 바로잡았습니다: 실패는 상한이었습니다([자세히](packages/galerkin/phase_change.md#전도-합과-newton-실패)).
