# Fixed

## English

- `galerkin`: `galerkin.phase_field_fracture2d` no longer stops with `PhaseFieldConvergenceError` when a load is
  held, reloaded exactly to an earlier maximum or reversed (load factors [1, 1], [1, 0.5, 1], [1, 0, 1], [1, -1] on
  a uniform bar): the damage active set compared the unconstrained update with the bound exactly, and with the
  gradient at rounding level the comparison flipped from sweep to sweep. It now keeps a band of 1e-12 (far below
  the KKT tolerance of 1e-10, which still checks every step). `simcase`'s `E-PATH-STOPPED` for
  `mechanics.phase_field_fracture2d` gives the iteration-limit advice only at the iteration limit, and says that
  raising it does not help for a failure inside a subproblem.
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md).

## 한국어

- `galerkin`: `galerkin.phase_field_fracture2d`가 하중을 유지하거나, 앞의 최댓값까지 정확히 다시 하중하거나, 반대로
  하는 경로(균일 막대의 하중 계수 [1, 1], [1, 0.5, 1], [1, 0, 1], [1, -1])에서 더 이상 `PhaseFieldConvergenceError`로
  멈추지 않습니다. 손상 활성 집합이 제약 없는 갱신을 경계와 정확히 비교했고, 기울기가 반올림 수준이라 비교가 순환마다
  뒤집혔습니다. 이제 1e-12 띠를 둡니다(KKT 허용값 1e-10보다 훨씬 작고, KKT는 여전히 모든 단계를 확인). `simcase`의
  `mechanics.phase_field_fracture2d` `E-PATH-STOPPED`는 반복 한도에서만 한도 조언을 하고, 하위 문제 안의 실패에서는
  한도를 올려도 도움이 되지 않는다고 말합니다. [상장 파괴](packages/galerkin/phase_field_fracture2d.md).
