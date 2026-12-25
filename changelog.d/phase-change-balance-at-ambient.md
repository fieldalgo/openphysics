# Fixed

## English

- `galerkin`: **the phase-change solves no longer refuse a body that has cooled to its ambient far from its melting range.** With a small h L/k a step's rows round above a uniform error that only its summed heat balance sees, and the Newton iteration stopped at its rounding floor with the balance failing: steel, copper and silicon bodies were refused after some 47 to 63 time constants in `solve_phase_change_heat`, `solve_phase_change_heat_regions` and `solve_phase_change_heat_3d`. The step now shifts every free node by one temperature so that the sum balances, only where the imbalance equals the sum of the free rows (else heat is lost outside them), and keeps the shift only if the rows still round at their floor. In leak injections the solves refuse the same leaks as before. A body with a side held at its ambient is still refused. [Phase change](docs/packages/galerkin/phase_change.md).

## 한국어

- `galerkin`: **상변화 풀이가 녹는 범위에서 먼 채 주위 온도까지 식은 물체를 더 거부하지 않습니다.** h L/k가 작으면 단계의 행이 합산 열수지만 보는 균일한 오차보다 크게 반올림하여, Newton 반복이 반올림 바닥에서 수지를 맞추지 못한 채 멈췄습니다. `solve_phase_change_heat`, `solve_phase_change_heat_regions`, `solve_phase_change_heat_3d`에서 강철, 구리, 실리콘 물체가 47에서 63 시간 상수 뒤에 거부됐습니다. 이제 단계가 모든 자유 노드를 한 온도만큼 옮겨 합을 맞추되, 불균형이 자유 행의 합과 같을 때만 하고(아니면 행 밖에서 열을 잃은 것), 옮긴 뒤에도 행이 반올림 바닥에 있을 때만 남깁니다. 누설 주입에서 풀이는 전과 같은 누설을 거부합니다. 한 면을 주위 온도로 고정한 물체는 여전히 거부됩니다. [상변화](packages/galerkin/phase_change.md).
