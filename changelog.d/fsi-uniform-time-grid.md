# Fixed

## English

- `galerkin.fsi`: **long uniform time grids are no longer refused.** `solve_st_venant_kirchhoff_dynamic_2d` asked for equal steps to 1e-12 of a step, which `numpy.linspace` grids exceed by rounding from about 8,000 steps on. It now uses the test of the other transient solvers. Uneven grids stay refused, and results on grids accepted before are unchanged.

## 한국어

- `galerkin.fsi`: **길고 균일한 시간 격자를 더는 거부하지 않습니다.** `solve_st_venant_kirchhoff_dynamic_2d`는 걸음들이 1e-12까지 같기를 요구했는데, `numpy.linspace` 격자는 약 8,000걸음부터 반올림만으로 이를 벗어납니다. 이제 다른 과도 풀이와 같은 판정을 씁니다. 균일하지 않은 격자는 여전히 거부하고, 전에 받던 격자의 결과는 그대로입니다.
