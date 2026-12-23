# Fixed

## English

- `galerkin.phase_change`: an edge listed twice for `inward_heat_flux` or `convection` (in two tags, twice in one tag, or reversed) was loaded twice, so a flux of 1 J/m entered as 2 J/m. Edges are now validated as `solve_transient_heat` validates them: an edge listed twice, an interior edge, or a flux on an edge whose two nodes are both prescribed is refused ([contract](docs/packages/galerkin/phase_change.md)).
- `galerkin.phase_change`: a step could stop after 50 Newton iterations while it was still converging, as in an ordinary ice block melted from a warm wall (5 cm, 50 cells and 50 steps stopped in its first step). Near an isothermal front the line search takes short steps and the residual falls slowly but steadily. A step may now take 1000 iterations plus 8 per free node, from measurements up to 5.3 per free node. The 81 strips of the earlier Newton study all converge with it, where the old cap stopped 24, and the kind's mushy D8 strip in 200 steps now runs ([details](docs/packages/galerkin/phase_change.md)).
- `galerkin.phase_change`: a step that met the residual target but not the solve's own heat balance check stopped with an error, as in a slab run toward its steady state (5 cm, 50 cells, 3e5 s in 1000 steps: the step ending at 80,400 s began converged by its residual, at 6.2e-13, and its balance was -1.06e-9 against 1e-10). The balance is now part of the convergence test, so such a step iterates on. A balance that cannot be met at the residual's rounding floor is refused in its own words. The reason text shows plain numbers rather than `np.float64(...)`.

## 한국어

- `galerkin.phase_change`: `inward_heat_flux`나 `convection`에 두 번 나온 변(두 꼬리표, 한 꼬리표 안에서 두 번, 또는 방향을 바꿔)이 두 번 적재되어, 1 J/m의 열유속이 2 J/m로 들어갔습니다. 이제 변을 `solve_transient_heat`와 같이 검사합니다. 두 번 나온 변, 안쪽 변, 두 절점이 모두 지정된 변의 열유속은 거부합니다([계약](packages/galerkin/phase_change.md)).
- `galerkin.phase_change`: 아직 수렴하던 단계가 Newton 반복 50회에서 멈출 수 있었습니다. 따뜻한 벽으로 녹이는 보통의 얼음 블록(5 cm, 50칸, 50단계)이 첫 단계에서 멈췄습니다. 등온 경계 근처에서는 선 탐색이 짧은 걸음을 받아들이고 잔차가 느리지만 꾸준히 줄어듭니다. 이제 한 단계는 반복 1000회에 자유 노드마다 8회를 더해 돌 수 있으며, 이는 자유 노드마다 최대 5.3회를 잰 결과에서 정했습니다. 앞선 Newton 연구의 띠 81개는 예전 상한에서 24개가 멈췄으나 이제 모두 수렴하고, 종류의 혼합 D8 띠 200걸음도 돌아갑니다([자세히](packages/galerkin/phase_change.md)).
- `galerkin.phase_change`: 잔차 기준은 맞췄지만 풀이 자신의 열수지 검사를 통과하지 못한 단계가 오류로 멈췄습니다. 정상 상태 쪽으로 돌리는 판(5 cm, 50칸, 3e5 s를 1000단계)에서 80,400 s에 끝나는 단계는 잔차 6.2e-13으로 이미 수렴한 채 시작했지만, 수지는 1e-10 대신 -1.06e-9였습니다. 이제 수지가 수렴 판정의 일부이므로 그런 단계는 반복을 이어 갑니다. 잔차의 반올림 바닥에서도 맞출 수 없는 수지는 별도의 문장으로 거부합니다. 이유 문장은 `np.float64(...)` 대신 보통의 숫자를 보여 줍니다.
