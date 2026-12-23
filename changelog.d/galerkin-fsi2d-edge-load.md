# Fixed

## English

- `galerkin`: **2D FSI no longer over-loads the solid at the ends of the interface.** At an interface node that also lies on another fluid boundary, the momentum residual is the reaction of the whole boundary around the node, and `solve_fsi_steady_2d` and `solve_transient_fsi_2d` handed all of it to the solid. Where the solid let such a node move, the neighbouring wall's or inflow's reaction loaded it too: a plug flush with the floor of a Poiseuille channel took 1.17 times its shear load and 1.33 times its pressure load at 2 cells per metre (nodal error 0.25). The interface load now leaves out the share of a boundary with a prescribed velocity, the integral of its discrete traction (in a transient step on the new mesh, so that the reaction holding a moving wall or inflow node does not go to the solid). The plug's interface force equals the consistent load of the exact traction to 3e-15. Cases whose interface ends are clamped, such as the Turek–Hron bar on its cylinder, are unchanged. [2D FSI](docs/packages/galerkin/fsi.md#validation).

## 한국어

- `galerkin`: **2D FSI가 경계면 끝에서 고체에 하중을 더 걸지 않습니다.** 다른 유체 경계에도 놓인 경계면 절점에서 운동량 잔차는 그 절점 둘레 경계 전체의 반력인데, `solve_fsi_steady_2d`와 `solve_transient_fsi_2d`는 그 전부를 고체에 넘겼습니다. 고체가 그런 절점을 움직일 수 있는 곳에서는 이웃 벽이나 유입의 반력도 걸렸습니다. Poiseuille 채널 바닥과 같은 높이에 박힌 마개는 미터당 셀 2개에서 전단 하중의 1.17배, 압력 하중의 1.33배를 받았습니다(절점 오차 0.25). 이제 경계면 하중은 처방 속도 경계의 몫, 곧 그 이산 견인력의 적분을 뺍니다(비정상 걸음에서는 새 격자 위에서, 그래서 움직이는 벽이나 유입 절점을 붙드는 반력은 고체로 가지 않습니다). 마개의 경계면 힘은 정확한 견인력의 일관 하중과 3e-15까지 같습니다. 원기둥에 붙은 Turek–Hron 막대처럼 경계면 끝이 고정된 경우는 바뀌지 않습니다. [2D FSI](packages/galerkin/fsi.md#검증).
