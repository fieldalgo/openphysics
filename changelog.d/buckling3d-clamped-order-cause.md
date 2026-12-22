# Added

## English

- `galerkin`: **why clamped 3D columns buckle at a lower convergence order is confirmed.** The clamped face holds back the lateral strain of Poisson's ratio. With ν = 0 (registered before it was run) the order is 3.57 instead of 2.14 and the load factor lies 0.051 % below the Engesser load instead of 0.219 % above it. The registered order with ν = 0.3 stays not met, and the solver is unchanged. [Linear buckling](docs/packages/galerkin/buckling3d.md#validation).

## 한국어

- `galerkin`: **고정단 3D 기둥 좌굴의 수렴 차수가 낮은 까닭을 확인했습니다.** 고정면이 푸아송 비에 따른 옆 방향 변형률을 막습니다. ν = 0(실행 전 등록)이면 차수가 2.14 대신 3.57이고, 하중계수는 Engesser 하중보다 0.219 % 높은 대신 0.051 % 낮습니다. ν = 0.3에서 등록한 차수는 미충족 그대로이고 풀이는 바뀌지 않습니다. [선형 좌굴](packages/galerkin/buckling3d.md#검증).
