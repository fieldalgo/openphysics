# Added

## English

- `galerkin`: **an opt-in restart trigger for the transient 2D fluid–structure coupling.** `solve_transient_fsi_2d(restart_trigger="gross-or-sustained")` restarts an attempt only when the interface residual grows past 100 times the attempt's first residual (and ten times the stopping level), or grows tenfold right after growing while above 1000 times that level. It leaves alone the single tenfold jumps and the late bounces near the tolerance that IQN-ILS recovers from, and which the default rule turns into restarts or failures. The default `"step-growth"` (tenfold growth between iterates) is unchanged, bit for bit. [2D FSI](docs/packages/galerkin/fsi.md#transient-coupling).

## 한국어

- `galerkin`: **비정상 2D 유체–구조 연성의 선택적 재시작 조건.** `solve_transient_fsi_2d(restart_trigger="gross-or-sustained")`는 경계면 잔차가 그 시도의 첫 잔차의 100배(그리고 멈춤 수준의 10배)를 넘거나, 커진 직후 다시 10배 커지면서 그 수준의 1000배를 넘을 때만 시도를 다시 시작합니다. IQN-ILS가 스스로 회복하는 한 번의 10배 도약과 허용 오차 근처의 늦은 되튐은 그냥 둡니다. 기본 규칙은 이것들을 재시작이나 실패로 만듭니다. 기본값 `"step-growth"`(반복 사이 10배 증가)는 비트까지 그대로입니다. [2D FSI](packages/galerkin/fsi.md#비정상-연성).
