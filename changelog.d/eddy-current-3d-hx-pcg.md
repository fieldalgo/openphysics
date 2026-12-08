# Added

## English

- `galerkin`: **Iterative solve for 3D eddy currents (internal module, opt-in).** `solve_eddy_current_3d(..., solver="hx-pcg")` solves the complex symmetric edge system on every edge off the flux walls by COCG with a real auxiliary-space (Hiptmair–Xu) preconditioner built on the optional PyAMG (`galerkin[amg]`), with a conductor-gradient block, projects the residual onto the range each iteration and accepts corrections on B. If any port column is not accepted, every column is solved directly; `solver_info` says which ran. The default `"direct"` path is unchanged bit for bit and never imports PyAMG. Against the direct solve on 15 registered mesh-and-frequency configurations (solenoids with a conducting core, with and without a flux wall, a two-port transformer and a wire, skin depth from 20 to 0.2 of the conductor size, up to 212,830 free edges): B within 8.4e-12, the impedance within 2.8e-13 and the loss within 5.4e-13, every column on the iterative path. On these single-layer meshes the direct solve stays 4 to 41 times faster. [3D eddy currents](docs/packages/galerkin/eddy_current_3d.md#iterative-solve-hx-pcg).

## 한국어

- `galerkin`: **3D 와전류의 반복 풀이(내부 모듈, 선택).** `solve_eddy_current_3d(..., solver="hx-pcg")`는 자속 벽 밖의 모든 변에서 복소 대칭 변 계를 COCG로 풀고, 선택 의존성 PyAMG(`galerkin[amg]`) 위에 세운 실수 보조 공간(Hiptmair–Xu) 전처리와 도체 기울기 블록을 씁니다. 매 반복에서 잔차를 치역으로 투영하고 보정은 B로 수락합니다. 포트 열 하나라도 수락되지 않으면 모든 열을 직접 풀며, `solver_info`가 어느 쪽이 실행됐는지 알려 줍니다. 기본 `"direct"` 경로는 비트까지 같고 PyAMG를 import하지 않습니다. 등록한 메시·주파수 15구성(자속 벽이 있고 없는 전도 코어 솔레노이드, 두 포트 변압기, 도선; 표피 깊이가 도체 크기의 20배에서 0.2배까지; 자유 변 212,830까지)에서 직접 풀이 대비 B 8.4e-12, 임피던스 2.8e-13, 손실 5.4e-13 이내이며 모든 열이 반복 경로에 남습니다. 이 한 층 메시들에서는 직접 풀이가 4–41배 빠릅니다. [3D 와전류](packages/galerkin/eddy_current_3d.md#반복-풀이-hx-pcg).
