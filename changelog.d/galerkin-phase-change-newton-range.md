# Changed

## English

- `galerkin.phase_change`: **the page states where Newton fails on nearly uniform strips, and what helps.** A second registered candidate (the clipped step with a stop on the step's heat balance) converged in all 81 strip runs and met every gate but one. That one, a case meant to test a step that starts converged, fails at its first step under every method, so the candidate is registered, not met and the solver is unchanged. The page lists the 24 strip runs that fail today, and how often each change converts them: half the cells 14, twice the steps 7, none two thirds; a clipped Newton step converged in all 81 study runs but is not in the solver ([details](docs/packages/galerkin/phase_change.md#the-conduction-sum-and-the-newton-failures)).

## 한국어

- `galerkin.phase_change`: **거의 균일한 띠에서 Newton이 실패하는 곳과 도움이 되는 것을 문서에 적었습니다.** 두 번째로 등록한 후보(단계 열수지로도 멈추는 자른 걸음)는 띠 실행 81개에서 모두 수렴하고 기준 하나만 빼고 모두 충족했습니다. 그 하나는 이미 수렴한 상태에서 시작하는 단계를 시험하려던 사례인데 어떤 방법으로도 첫 단계에서 실패하므로, 후보는 registered, not met이고 풀이는 바뀌지 않습니다. 문서는 오늘 실패하는 띠 실행 24개와, 각 변경이 수렴시키는 수(칸 절반 14개, 단계 두 배 7개, 3분의 2에 이르는 것은 없음)를 적습니다. 자른 Newton 걸음은 연구 실행 81개에서 모두 수렴했지만 풀이에 들어 있지 않습니다([자세히](packages/galerkin/phase_change.md#전도-합과-newton-실패)).
