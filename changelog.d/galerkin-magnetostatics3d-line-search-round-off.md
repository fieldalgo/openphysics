# Fixed

## English

- `galerkin`: the 3D nonlinear magnetostatic Newton no longer refuses a solve whose line search reaches the rounding of the energy functional. On a Frohlich rod mesh, Newton stalled one iterate short of its stop (free residual 1.6e-10 against the tolerance 1e-10): all 30 halvings failed because the Armijo decrease asked for was below the rounding.
  - When the Armijo decrease asked for is at most 1e-12 times the functional's scale and every halving fails, the line search now accepts the first halving that lowers the free residual.
  - Convergence is still decided only by the existing stop.
  - Every solve that converged before is unchanged.

  [3D magnetostatics](docs/packages/galerkin/magnetostatics_3d.md).

## 한국어

- `galerkin`: 3D 비선형 정자기 Newton이, 선 탐색이 에너지 범함수의 반올림에 닿은 풀이를 더 이상 거부하지 않습니다. Frohlich 막대 메시에서 Newton이 정지 직전 반복(자유 잔차 1.6e-10, 허용치 1e-10)에서 멈췄습니다: 요구한 Armijo 감소가 반올림 아래라서 30번의 반감이 모두 실패했습니다.
  - 요구하는 Armijo 감소가 범함수 규모의 1e-12배 이하이고 반감이 모두 실패하면, 선 탐색은 이제 자유 잔차를 낮추는 첫 반감을 받습니다.
  - 수렴은 여전히 기존 정지 규칙만 정합니다.
  - 전에 수렴하던 풀이는 모두 그대로입니다.

  [3D 정자기](packages/galerkin/magnetostatics_3d.md).
