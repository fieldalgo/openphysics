# Fixed

## English

- `galerkin`: **with `solver="gmres"`, `solve_buoyant_flow_3d` no longer accepts a state whose error estimate did not converge.** Where the FGMRES solve that estimates the error left stalled, the state was accepted on the residual's test alone: with every estimate solve forced to stall, an air cube at Ra 2.7e5 and 1e-9 K came back 4.7e-3 off, where the warning states 8.6e-5. Such a state is now not judged and Newton goes on; if no state is judged, the error names the stalled estimate and advises `solver="direct"` or a start at a lower Rayleigh number. After a stalled Newton linear solve the best judged state is returned if its estimate is at most 1e-4. [Buoyant flow in 3D](docs/packages/galerkin/buoyant_flow3d.md).

## 한국어

- `galerkin`: **`solver="gmres"`에서 `solve_buoyant_flow_3d`가 오차 어림이 수렴하지 않은 상태를 더는 받아들이지 않습니다.** 남은 오차를 어림하는 FGMRES 풀이가 정체하면 그 상태를 잔차 기준만으로 받아들였습니다: 어림 풀이를 모두 정체시키면 Ra 2.7e5, 1e-9 K의 공기 정육면체가 경고가 밝힌 8.6e-5 대신 4.7e-3 벗어나 돌아왔습니다. 이제 그런 상태는 판정하지 않고 Newton을 계속하며, 판정된 상태가 없으면 오류가 정체한 어림을 밝히고 `solver="direct"`나 더 낮은 Rayleigh 수에서의 시작을 권합니다. Newton 선형 풀이가 정체한 뒤에는 어림이 1e-4 이하인 판정된 가장 나은 상태를 돌려줍니다. [3D 부력 유동](packages/galerkin/buoyant_flow3d.md).
