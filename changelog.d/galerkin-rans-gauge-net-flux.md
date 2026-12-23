# Fixed

## English

- `galerkin`: **RANS refuses held velocities that do not balance under the pressure gauge, and nearly axis-parallel edges no longer count as outlets.** With velocity held on every boundary edge (at least its normal part), `solve_rans_spalart_allmaras_2d` adds a mean-zero pressure gauge whose multiplier took up any defect of the held boundary flux: an outlet held shut, an outlet profile 1 % short and a half channel 5 % short all converged while losing that mass. Such data are now refused, as in `galerkin.navier_stokes`, with the same tolerance. The rule that an edge whose free component has a part along its normal fixes the pressure counted edges turned by 2e-9 as outlets, which left the pressure undetermined. A free component now counts as tangential up to |n_c| = 1e-3 and as normal from 0.25, and an edge between the two is refused; a half channel turned by up to 1e-3 keeps its wall shear to 2e-3. [2D RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: **RANS가 압력 기준 아래에서 균형이 맞지 않는 고정 속도를 거부하고, 축에 거의 평행한 변을 더는 출구로 보지 않습니다.** 모든 경계 변에서 속도(적어도 법선 부분)를 고정하면 `solve_rans_spalart_allmaras_2d`는 평균 0 압력 기준을 더합니다. 그 승수가 고정한 경계 유량의 결손을 떠맡았습니다. 그래서 닫아 둔 출구, 1 % 모자란 출구 단면, 5 % 모자란 반 수로가 모두 그 질량을 잃은 채 수렴했습니다. 이제 이런 자료는 `galerkin.navier_stokes`처럼 같은 허용오차로 거부합니다. 또 '자유 성분이 법선 방향 성분을 가진 변은 압력을 정한다'는 규칙이 2e-9만큼 돌린 변까지 출구로 세어, 압력이 정해지지 않았습니다. 이제 자유 성분은 |n_c| = 1e-3까지 접선으로, 0.25부터 법선으로 보고, 그 사이의 변은 거부합니다. 1e-3까지 돌린 반 수로는 벽 전단을 2e-3 안으로 지킵니다. [2D RANS](packages/galerkin/rans.md).
