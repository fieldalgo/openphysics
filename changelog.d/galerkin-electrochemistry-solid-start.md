# Changed

## English

- `galerkin.electrochemistry`: a steady solve starts each porous electrode's solid potential at its collector's prescribed potential, or, without one, at its equilibrium potential U plus the electrolyte's start potential, instead of 0 V. An electrode with U far from 0 V no longer starts far from its solution. With U = 3.9 V and a 3.6 V collector the factorisation was singular; U = 0.5 to 2 V took 12 to 41 iterations and now takes 8. Steady cases that converged before give the same answers: the electrochemistry tests to 3.5e-16 relative in no more iterations, and the porous electrode tests to 1.6e-10, where some take up to 7 more iterations. The time path is unchanged.

## 한국어

- `galerkin.electrochemistry`: 정상 풀이는 다공성 전극마다 고체 전위를 0 V가 아니라 집전체에 정한 전위에서, 그것이 없으면 평형 전위 U에 전해질의 시작 전위를 더한 값에서 시작합니다. U가 0 V에서 먼 전극이 더는 해에서 멀리 시작하지 않습니다. U = 3.9 V, 집전체 3.6 V에서는 분해가 특이했고, U = 0.5–2 V는 12–41회 걸리던 것이 이제 8회입니다. 전에 수렴하던 정상 사례는 같은 답을 줍니다. 전기화학 시험은 상대 3.5e-16까지 더 많지 않은 반복으로, 다공 전극 시험은 1.6e-10까지 주며 그 가운데 몇은 반복이 7회까지 늡니다. 시간에 따른 경로는 그대로입니다.
