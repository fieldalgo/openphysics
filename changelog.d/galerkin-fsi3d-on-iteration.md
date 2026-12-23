# Added

## English

- `galerkin`: **a progress callback for steady 3D fluid–structure interaction.** `solve_fsi_steady_3d(on_iteration=callable)` is given a read-only mapping after every coupling iteration (load step, iteration, change, and at a converged load step the interface displacement, the flow and the solid result). Every array of the result is the same bit for bit with and without it. `momentum_residual_3d`, `traction_load_3d` and `edge_ratio_3d` give the pieces of the momentum balance and the stretched-cell measure. [Steady 3D FSI](docs/packages/galerkin/fsi3d.md#inputs).

## 한국어

- `galerkin`: **정상 3D 유체–구조 연성의 진행 콜백.** `solve_fsi_steady_3d(on_iteration=callable)`는 연성 반복마다 읽기 전용 매핑(하중 단계, 반복, 변화량, 하중 단계가 수렴하면 경계면 변위, 유동과 고체 결과)을 받습니다. 결과의 모든 배열은 콜백이 있든 없든 비트 단위로 같습니다. `momentum_residual_3d`, `traction_load_3d`, `edge_ratio_3d`는 운동량 균형의 재료와 늘어난 셀의 척도를 줍니다. [정상 3D FSI](packages/galerkin/fsi3d.md#입력).
