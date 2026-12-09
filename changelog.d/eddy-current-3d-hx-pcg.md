# Added

## English

- `galerkin`: **Iterative solve for 3D eddy currents (internal module, opt-in).** `solve_eddy_current_3d(..., solver="hx-pcg")` solves the complex symmetric edge system on every edge off the flux walls by COCG with a real auxiliary-space (Hiptmair–Xu) preconditioner built on the optional PyAMG (`galerkin[amg]`), with a conductor-gradient block, projects the residual onto the range each iteration and accepts corrections on B. If any port column is not accepted, every column is solved directly; `solver_info` says which ran. The default `"direct"` path is unchanged bit for bit and never imports PyAMG.

## 한국어

- `galerkin`: **3D 와전류의 반복 풀이(내부 모듈, 선택).** `solve_eddy_current_3d(..., solver="hx-pcg")`는 자속 벽 밖의 모든 변에서 복소 대칭 변 계를 COCG로 풀고, 선택 의존성 PyAMG(`galerkin[amg]`) 위에 세운 실수 보조 공간(Hiptmair–Xu) 전처리와 도체 기울기 블록을 씁니다. 매 반복에서 잔차를 치역으로 투영하고 보정은 B로 수락합니다. 포트 열 하나라도 수락되지 않으면 모든 열을 직접 풀며, `solver_info`가 어느 쪽이 실행됐는지 알려 줍니다. 기본 `"direct"` 경로는 비트까지 같고 PyAMG를 import하지 않습니다.
