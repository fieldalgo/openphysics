# Fixed

## English

- `galerkin.solve_transient_heat_3d` splits each interval's increment into the conductance-weighted mean of every region without a prescribed temperature and the remainder, enters the mean's conduction only across the edges to other regions and through convection, and refines the solve once against that split (with thermal contact, from the capacity rows of the bordered system). Two solids of k = 1 and 1e8 held by convection, warming from 300 K over geometric steps from 1e-3 to 1e3 s, had intervals unbalanced by up to 3.3e-8 of the throughput (3.8e-8 with contact); every interval now balances to 1.3e-11. Each row of the assembled conductance must sum to zero within 64 eps of its absolute sum, or the solve is refused: a hidden heat sink of 1e-6 to 1e-10 of the diagonal on such solids without contact was accepted. Runs with a region without a prescribed temperature take one more solve per interval and can change in the last bits. [Transient 3D heat](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- `galerkin.solve_transient_heat_3d`는 구간마다 증분을 고정 온도가 없는 영역마다의 전도 가중 평균과 나머지로 나누고, 평균의 전도는 다른 영역으로 가는 변과 대류로만 넣으며, 그 나눔에 대고 한 번 보정해 풉니다(열접촉이 있으면 테두리 선형계의 열용량 행으로). 대류로 잡힌 k = 1과 1e8 두 고체를 300 K에서 1e-3~1e3 s의 기하 간격으로 데우면 구간 수지가 처리량의 최대 3.3e-8(열접촉이 있으면 3.8e-8) 어긋났으나, 이제 모든 구간이 1.3e-11 이내입니다. 조립된 전도 행렬의 각 행 합이 그 행 절댓값 합의 64 eps 이내로 0이어야 하고, 아니면 풀이를 거부합니다. 열접촉 없이 대류로 잡힌 그런 고체에서 대각의 1e-6~1e-10인 숨은 흡열이 수락되었습니다. 고정 온도가 없는 영역이 있는 풀이는 구간마다 풀이를 한 번 더 하고 마지막 비트가 바뀔 수 있습니다. [3D 과도 열](packages/galerkin/transient_heat3d.md).
