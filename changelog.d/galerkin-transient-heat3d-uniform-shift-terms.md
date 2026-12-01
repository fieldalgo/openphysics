# Added

## English

- `galerkin`: **`transient_heat3d.uniform_shift_terms` gives the three sums that make the heat rate of a uniform temperature shift.** For the inputs `solve_transient_heat_3d` takes, it returns the free capacity `1ᵀ M_FF 1` (J/K), the convection conductance among free nodes `1ᵀ H_FF 1` (W/K) and the conduction from free to prescribed nodes `−1ᵀ K_FD 1` (W/K), from matrices assembled as the solve assembles them, so a caller can turn an energy imbalance of an interval into a temperature-level error without reaching galerkin's internals. The solve and its result are unchanged. [Transient heat in 3D](docs/packages/galerkin/transient_heat3d.md#the-heat-rate-of-a-uniform-shift).

## 한국어

- `galerkin`: **`transient_heat3d.uniform_shift_terms`가 균일한 온도 이동의 열률을 이루는 합 세 개를 줍니다.** `solve_transient_heat_3d`가 받는 입력에 대해, 풀이가 조립하는 대로 조립한 행렬에서 자유 열용량 `1ᵀ M_FF 1`(J/K), 자유 절점 사이의 대류 컨덕턴스 `1ᵀ H_FF 1`(W/K), 자유 절점에서 고정 절점으로의 전도 `−1ᵀ K_FD 1`(W/K)을 돌려줍니다. 호출하는 쪽은 galerkin 내부에 손대지 않고 구간의 에너지 불균형을 온도 수준의 오차로 바꿀 수 있습니다. 풀이와 그 결과는 그대로입니다. [3D 과도 열전도](packages/galerkin/transient_heat3d.md#균일한-이동의-열률).
