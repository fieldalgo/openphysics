# Fixed

## English

- `galerkin.porous_flow`, `galerkin.poroelasticity`: **BDF2 no longer refuses long uniform time grids.** It asked for a spread of the steps of at most 1e-12, which `numpy.linspace` grids exceed by rounding from about 8,000 steps on (10,000 steps on 0 to 1 s). Such a grid now takes two factorizations whatever its length. Uneven grids stay refused, and results on grids accepted before are unchanged.

## 한국어

- `galerkin.porous_flow`, `galerkin.poroelasticity`: **BDF2가 길고 균일한 시간 격자를 더는 거부하지 않습니다.** 걸음의 편차가 1e-12 이하이기를 요구했는데, `numpy.linspace` 격자는 약 8,000걸음부터(0에서 1초까지는 10,000걸음) 반올림만으로 이를 벗어납니다. 이제 이런 격자는 길이와 상관없이 인수분해를 두 번만 합니다. 균일하지 않은 격자는 여전히 거부하고, 전에 받던 격자의 결과는 그대로입니다.
