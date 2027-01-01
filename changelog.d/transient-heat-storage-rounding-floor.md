# Fixed

## English

- `galerkin`: **a transient heat body relaxed to its ambient is not refused for the rounding of its storage rate.** The step's heat balance accepted, beyond its cap, an imbalance within the rounding of the convection term's summands only; the storage rate M (T - T_prev) / dt, a difference of two nearly equal temperatures, rounds far above that for short steps. A relaxed body refused its first step of 1 s, and macOS a step of 5000 s. The storage rate's own rounding now counts too. [Transient heat](docs/packages/galerkin/transient_heat.md).

## 한국어

- `galerkin`: **주변 온도까지 식은 과도 열 물체가 저장률의 반올림 때문에 거부되지 않습니다.** 단계의 열 균형은 상한을 넘어서는 대류 항 합산 항의 반올림 안의 불균형만 받아들였는데, 거의 같은 두 온도의 차인 저장률 M (T - T_prev) / dt는 짧은 단계에서 그보다 훨씬 크게 반올림됩니다. 식은 물체가 1 s의 첫 단계를, macOS에서는 5000 s 단계를 거부했습니다. 이제 저장률 자신의 반올림도 셉니다. [과도 열](packages/galerkin/transient_heat.md).
