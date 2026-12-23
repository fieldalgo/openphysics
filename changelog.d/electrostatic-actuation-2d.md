# Added

## English

- `galerkin`: **electrostatic actuation and pull-in in 2D.** `galerkin.electrostatic_actuation` couples a St. Venant–Kirchhoff electrode with the field in the gap it closes, from one discrete potential with the exact tangent, and follows the voltage–displacement curve through pull-in by arc length. An elastic column matches its scalar equation to 3e-13, pull-in included; clamped beams approach the beam equation at order 2 in h/L (0.07 % at 1/80); an independent staggered scikit-fem solve agrees to 0.014 %. Voltages above pull-in, unstable states and unconverged steps raise typed errors instead of returning a state. Stability is decided by counting negative eigenvalues; where a soft, thick layer ripples before the voltage has its maximum, the lower voltage is reported as `stability_limit_electric_potential`, with a warning. [Electrostatic actuation](docs/packages/galerkin/electrostatic_actuation.md).

## 한국어

- `galerkin`: **2D 정전 구동과 풀인.** `galerkin.electrostatic_actuation`이 St. Venant–Kirchhoff 전극과 그 전극이 좁히는 간극의 전기장을 하나의 이산 퍼텐셜과 정확한 접선으로 함께 풀고, 호장법으로 풀인을 지나 전압–변위 곡선을 따라갑니다. 탄성 기둥은 풀인을 포함해 스칼라 식과 3e-13까지 같고, 고정 보는 h/L의 2차로 보 방정식에 다가가며(1/80에서 0.07 %), 번갈아 푸는 독립 scikit-fem 풀이와 0.014 % 안에서 맞습니다. 풀인보다 높은 전압, 불안정한 상태, 수렴하지 않은 걸음은 상태를 돌려주지 않고 정해진 오류를 냅니다. 안정성은 음의 고유값을 세어 판정합니다. 무르고 두꺼운 층이 전압의 최댓값보다 먼저 잔물결로 불안정해지면, 그 더 낮은 전압을 `stability_limit_electric_potential`로 알리고 경고합니다. [정전 구동](packages/galerkin/electrostatic_actuation.md).
