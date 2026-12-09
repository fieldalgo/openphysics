# Added

## English

- `galerkin`: **Iterative solve for linear 3D magnetostatics (internal module, opt-in).** `solve_magnetostatics_3d(..., solver="hx-pcg")` solves the ungauged edge system by conjugate gradients with an auxiliary-space (Hiptmair–Xu) preconditioner built on the optional PyAMG (`galerkin[amg]`), accepts corrections on B and falls back to the direct solve when the iteration is not accepted; the default `"direct"` path is unchanged bit for bit and never imports PyAMG. Against the direct solve on the T1 toroid: B within 1.6e-12 and the inductance within 3.5e-13 up to 357,702 free edges (17 s and 1.1 GB against 605 s and 10.2 GB). On the S1 solenoid without flux walls the preconditioner fails and every mesh falls back to the direct solve (a registered criterion not met). [3D magnetostatics](docs/packages/galerkin/magnetostatics_3d.md#iterative-solve-hx-pcg).

## 한국어

- `galerkin`: **선형 3D 정자기의 반복 풀이(내부 모듈, 선택).** `solve_magnetostatics_3d(..., solver="hx-pcg")`는 게이지 없는 변 계를 선택 의존성 PyAMG(`galerkin[amg]`) 위의 보조 공간(Hiptmair–Xu) 전처리 공액 기울기법으로 풀고, 보정을 B로 수락하며, 수락되지 않으면 직접 풀이로 대체합니다. 기본 `"direct"` 경로는 비트까지 같고 PyAMG를 import하지 않습니다. T1 토로이드에서 직접 풀이 대비 B 1.6e-12, 인덕턴스 3.5e-13 이내, 자유 변 357,702까지(605 s·10.2 GB 대신 17 s·1.1 GB). 자속 벽 없는 S1 솔레노이드에서는 전처리가 실패해 모든 메시가 직접 풀이로 대체됩니다(등록 기준 미달). [3D 정자기](packages/galerkin/magnetostatics_3d.md#반복-풀이-hx-pcg).
