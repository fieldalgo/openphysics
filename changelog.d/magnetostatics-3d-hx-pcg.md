# Added

## English

- `galerkin`: **Iterative solve for linear 3D magnetostatics (internal module, opt-in).** `solve_magnetostatics_3d(..., solver="hx-pcg")` solves the ungauged edge system by conjugate gradients with an auxiliary-space (Hiptmair–Xu) preconditioner built on the optional PyAMG (`galerkin[amg]`), accepts corrections on B and falls back to the direct solve when the iteration is not accepted; the default `"direct"` path is unchanged bit for bit and never imports PyAMG. Against the direct solve on the T1 toroid: Each iteration projects the residual and the preconditioner output onto the range of the curl-curl block, and the residual projection before a correction accepts at a rounding floor. Against the direct solve on 19 registered meshes (toroids and solenoids, with and without flux walls, six of them made only for the judged runs): B within 9.4e-11 and the inductances within 1.7e-11, every mesh on the iterative path. Up to 357,702 free edges on the T1 toroid: 80 s and 1.1 GB against 590 s and 10.2 GB; on solenoid meshes the direct solve stays 15 to 27 times faster. [3D magnetostatics](docs/packages/galerkin/magnetostatics_3d.md#iterative-solve-hx-pcg).

## 한국어

- `galerkin`: **선형 3D 정자기의 반복 풀이(내부 모듈, 선택).** `solve_magnetostatics_3d(..., solver="hx-pcg")`는 게이지 없는 변 계를 선택 의존성 PyAMG(`galerkin[amg]`) 위의 보조 공간(Hiptmair–Xu) 전처리 공액 기울기법으로 풀고, 보정을 B로 수락하며, 수락되지 않으면 직접 풀이로 대체합니다. 기본 `"direct"` 경로는 비트까지 같고 PyAMG를 import하지 않습니다. 매 반복에서 잔차와 전처리 출력을 curl-curl 블록의 치역으로 투영하고, 보정 전 잔차 정사영은 반올림 바닥에서 수락합니다. 등록 메시 19개(자속 벽 있는·없는 토로이드와 솔레노이드, 그중 여섯은 판정 실행용으로만 만듦)에서 직접 풀이 대비 B 9.4e-11, 인덕턴스 1.7e-11 이내이며 모든 메시가 반복 경로에 남습니다. T1 토로이드 자유 변 357,702에서 590 s·10.2 GB 대신 80 s·1.1 GB; 솔레노이드 메시에서는 직접 풀이가 15 – 27배 빠릅니다. [3D 정자기](packages/galerkin/magnetostatics_3d.md#반복-풀이-hx-pcg).
