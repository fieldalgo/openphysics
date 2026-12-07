# Fixed

## English

- `galerkin`: **the heat-balance check no longer refuses exact solutions of long, finely meshed bodies.** The steady 2D and 3D (P1, P2, with radiation, natural convection or k(T)) and the transient 2D and radiating 3D heat solves accepted an imbalance of 1e-10 of the throughput only; the rates come from residuals rounded at eps times each node's scale, so the exact discrete solution of a 4 m rod in 1 mm cells already had 2.3e-10 and raised `ValueError`. The check now adds the rounding floor of its own sum, 4 eps times the sum of the nodal residual scales (the thermal-contact balances keep their 32 eps). Where a refused balance leads the 3D solves to a second solve (re-estimated references, or the direct solve after the iteration), the relative test alone still triggers it, and the floor decides only the solve that ends the call. The relative tolerance is unchanged and no computed value changes; injected imbalances of 1e-8 of the throughput are still refused on rods up to 4000 cells. [Steady 3D heat](docs/packages/galerkin/thermal3d.md).

## 한국어

- `galerkin`: **열수지 검사가 길고 촘촘한 물체의 정확해를 더는 거절하지 않습니다.** 정상 2D·3D(P1, P2, 복사·자연 대류·k(T) 포함)와 과도 2D·복사 3D 열 풀이는 처리량의 1e-10만 불균형으로 받았습니다. 열률은 절점 규모의 eps배로 반올림된 잔차에서 나오므로, 1 mm 칸의 4 m 막대는 정확한 이산해도 이미 2.3e-10이어서 `ValueError`가 났습니다. 이제 검사에 그 합 자체의 반올림 바닥, 절점 잔차 규모 합의 4 eps를 더합니다(열 접촉 수지는 32 eps 그대로). 거부된 수지가 3D 풀이를 두 번째 풀이(다시 추정한 기준 온도, 반복 풀이 뒤의 직접 풀이)로 보내는 곳에서는 여전히 상대 검사만으로 그 재시도를 정하고, 바닥은 호출을 끝내는 풀이만 판정합니다. 상대 허용치는 그대로이고 계산값은 바뀌지 않으며, 처리량의 1e-8 불균형을 넣으면 4000칸까지의 막대에서 여전히 거절합니다. [정상 3D 열](packages/galerkin/thermal3d.md).
