# Added

## English

- `galerkin`: **the internal ten-node steady 3D heat solve takes an opt-in iteration.** `galerkin._thermal3d_p2.solve_steady_heat(..., preconditioner="diagonal" | "amg")` uses the P1 iteration above 10,000 free unknowns; a result the residual or heat-balance check refuses goes to the direct solve, which decides. The default (`None`) stays direct at every size. [Iteration for the ten-node solve](docs/packages/galerkin/thermal3d.md#iteration-for-the-ten-node-solve).

## 한국어

- `galerkin`: **내부 10절점 정상 3D 열 풀이가 선택 반복을 받습니다.** `galerkin._thermal3d_p2.solve_steady_heat(..., preconditioner="diagonal" | "amg")`는 자유 미지수 10,000개를 넘으면 P1 반복을 쓰고, 잔차나 열수지 검사가 거부한 결과는 직접 풀이가 결정합니다. 기본값(`None`)은 모든 크기에서 직접 풀이입니다. [10절점 풀이의 반복](packages/galerkin/thermal3d.md#10절점-풀이의-반복).
