# Fixed

## English

- `galerkin`, `simcase`: **long uniform time grids are no longer refused.** The transient eddy-current (2D, 3D), rotating-machine, circuit, level-set and transient Navier–Stokes solvers and `em.transient_eddy3d` documents refused `numpy.linspace` grids from about 8,000 steps on, whose instants differ from a uniform grid by rounding only. That rounding is now allowed, up to 1e-9 of a step; uneven grids stay refused, and results on grids accepted before are unchanged.

## 한국어

- `galerkin`, `simcase`: **길고 균일한 시간 격자를 더는 거부하지 않습니다.** 과도 와전류(2D, 3D), 회전기, 회로, 등위 집합, 과도 Navier–Stokes 풀이와 `em.transient_eddy3d` 문서는 반올림만큼만 어긋난 `numpy.linspace` 격자를 약 8,000걸음부터 거부했습니다. 이제 걸음의 1e-9까지 그 반올림을 허용합니다. 균일하지 않은 격자는 여전히 거부하고, 전에 받던 격자의 결과는 그대로입니다.
