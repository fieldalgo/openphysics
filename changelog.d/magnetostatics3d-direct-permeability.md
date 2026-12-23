# Fixed

## English

- `galerkin`, `simcase`: **a direct 3D magnetostatic solve beside iron of a large permeability keeps its digits.** The flux density was up to 1e-8 off at `mu_r` = 1e5 and 1.7e-7 at 1e6, without a notice, from the rounding of the assembled matrix. Above a ratio of the permeabilities of 4,500 the solve is now corrected once by its own factor, from the flux density of each tetrahedron; the measured errors are at most 9e-16 times `mu_r`. The energy is then summed from the flux density. Direct solves at smaller ratios give the same bits as before. JAX and PyTorch solves are included, the nonlinear, eddy-current and transient ones are not ([details](docs/packages/galerkin/magnetostatics_3d.md#large-permeabilities)).
- `galerkin`, `simcase`: a direct 3D magnetostatic solve that rounding has spoiled is refused with a ValueError. At `mu_r` = 1e12 with `tree="dfs"` the flux density could be 100 % wrong without a notice. No solve measured up to 1e6 is refused.

## 한국어

- `galerkin`, `simcase`: **투자율이 큰 철 옆에서 3D 정자기 직접 풀이가 자릿수를 지킵니다.** 조립한 행렬의 반올림 때문에 자속밀도가 `mu_r` 1e5에서 1e-8, 1e6에서 1.7e-7까지 알림 없이 틀렸습니다. 이제 투자율의 비가 4,500을 넘으면 사면체마다의 자속밀도에서 구한 잔차로, 자기 분해를 써서 한 번 보정합니다. 잰 오차는 `mu_r`의 9e-16배 이하입니다. 에너지도 그때는 자속밀도에서 더합니다. 비가 그보다 작은 직접 풀이의 답은 전과 비트까지 같습니다. JAX와 PyTorch 풀이도 같고, 비선형, 와전류, 과도 풀이는 아닙니다([자세히](packages/galerkin/magnetostatics_3d.md#큰-투자율)).
- `galerkin`, `simcase`: 반올림으로 망가진 3D 정자기 직접 풀이를 ValueError로 거부합니다. `mu_r` 1e12에서 `tree="dfs"`를 쓰면 자속밀도가 알림 없이 100 %까지 틀릴 수 있었습니다. 1e6까지 잰 풀이는 하나도 거부되지 않습니다.
