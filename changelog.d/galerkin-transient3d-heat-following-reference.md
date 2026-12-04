# Fixed

## English

- `galerkin.solve_transient_heat_3d` moves the reference temperature of each region without a prescribed temperature to its conductance-weighted mean before every interval, instead of keeping the ambient or the initial mean, and solves the interval system with thermal contact with one refinement solve. Two solids of k = 1 and 1e8 held by convection alone had the hot-face rate up to 5.4e-7 of the series heat rate off (9.5e-9 with a contact conductance between them), and with contact a start 40 K away was refused on the first interval in 10 of 48 cases at k = 1e8; every rate is now within 2.2e-14 and none is refused. A hidden heat sink is still refused. Every transient run with thermal contact takes one more solve per interval and can change in the last bits. [Transient 3D heat](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- `galerkin.solve_transient_heat_3d`는 고정 온도가 없는 영역의 기준 온도를 주변 온도나 초기 평균에 고정하지 않고 매 구간 전에 전도 행 가중 평균으로 옮기며, 열접촉이 있는 구간 선형계는 보정 풀이를 한 번 더 합니다. 대류로만 잡힌 k = 1과 1e8 두 고체는 고온면 열량이 직렬 열류에서 최대 5.4e-7(사이에 접촉 열전달 계수가 있으면 9.5e-9) 벗어났고, 열접촉이 있을 때 40 K 떨어진 출발은 k = 1e8의 48개 경우 중 10개가 첫 구간에서 거부됐으나, 이제 모든 열량이 2.2e-14 이내이고 거부되지 않습니다. 숨은 열 손실은 여전히 거부합니다. 열접촉이 있는 모든 과도 풀이는 구간마다 풀이를 한 번 더 하고 마지막 비트가 바뀔 수 있습니다. [3D 과도 열](packages/galerkin/transient_heat3d.md).
