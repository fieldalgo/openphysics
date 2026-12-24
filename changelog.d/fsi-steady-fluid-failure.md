# Fixed

## English

- `galerkin`, `simcase`: **A steady fluid–structure solve whose fluid iteration fails is refused as the page says.** `solve_fsi_steady_2d` raised the fluid's `NavierStokesConvergenceError`, which its page does not name; it now raises `FsiConvergenceError` with the coupling iteration, and the fluid's error is chained. `fsi.steady2d` reports it as `E-DOMAIN` at the physics entry. The message no longer suggests `initial_velocity`, which the document refuses. It suggests a lower velocity or `fsi.transient2d`. [Failures](docs/packages/simcase/fsi2d.md#failures).

## 한국어

- `galerkin`, `simcase`: **유체 반복이 실패한 정상 유체–구조 풀이를 문서에 적힌 대로 거부합니다.** `solve_fsi_steady_2d`는 문서에 없는 유체의 `NavierStokesConvergenceError`를 냈습니다. 이제 연성 반복 번호를 담은 `FsiConvergenceError`를 내고, 유체의 오류를 그 원인으로 잇습니다. `fsi.steady2d`는 이것을 물리 항목의 `E-DOMAIN`으로 알립니다. 문서가 거부하는 `initial_velocity`는 더 권하지 않고, 속도를 낮추거나 `fsi.transient2d`로 풀라고 권합니다. [실패](packages/simcase/fsi2d.md#실패).
