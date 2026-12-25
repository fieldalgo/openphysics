# Fixed

## English

- `galerkin.elastohydrodynamic`: the solvers of the lubricated contacts, above all `solve_thermal_line_contact`, no longer hand a matrix with NaN to the linear solver. A heavy, fast contact did so, and there Python ended once with a segmentation fault; otherwise the user saw "Factor is exactly singular". Such a step now counts as failed and is taken again, smaller, or the call ends with `ElastohydrodynamicConvergenceError`. [The line contact with heat](docs/packages/galerkin/thermal_elastohydrodynamic.md).

## 한국어

- `galerkin.elastohydrodynamic`: 윤활 접촉 풀이, 특히 `solve_thermal_line_contact`가 NaN이 든 행렬을 선형 풀이에 넘기지 않습니다. 하중이 크고 빠른 접촉에서 그런 일이 있었고, 한 번은 파이썬이 분할 오류로 끝났습니다. 그 밖에는 "Factor is exactly singular"라는 오류가 나왔습니다. 이제 그런 단계는 실패로 보고 더 작게 다시 풀거나, `ElastohydrodynamicConvergenceError`로 끝납니다. [열을 포함한 선접촉](packages/galerkin/thermal_elastohydrodynamic.md).
