# Fixed

## English

- `galerkin.cohesive_zone2d`, `galerkin.cohesive_zone3d`: a load step could stop or end in another equilibrium, mostly on interfaces with few elements across the softening zone, depending on the processor and on the number of load steps. Each increment is now checked for a snap-back it may have passed over, and halved. In 300 random coarse 2D models, chosen before the run and solved in 1, 4, 6 and 12 steps, all 6,900 loads agree with a path in 60 steps. Three recorded loads of the 3D page are corrected (by 1.5, 1.6 and 7.0 %). Large steps leave a smaller error in the external work and warn less often. On interfaces with fewer than 4 elements across the zone a solve takes about twice the factorizations; the warning below 2 elements stays. [Load path](docs/packages/galerkin/cohesive_zone3d.md#solution).

## 한국어

- `galerkin.cohesive_zone2d`, `galerkin.cohesive_zone3d`: 주로 연화 영역의 요소가 적은 계면에서 하중 단계가 멈추거나 다른 평형으로 갈 수 있었고, 이는 프로세서와 하중 단계 수에 따라 달랐습니다. 이제 증분마다 snap-back을 건너뛰었는지 검사하고 반으로 나눕니다. 실행 전에 정한 무작위 성긴 2D 모델 300개를 1, 4, 6, 12단계로 풀었을 때 하중 6,900개가 모두 60단계 경로와 같습니다. 3D 문서의 실행에 기록한 하중 셋을 바로잡았습니다(1.5, 1.6, 7.0 %). 큰 단계의 외부 일 오차가 줄어 경고도 덜 뜹니다. 연화 영역의 요소가 4개보다 적으면 행렬 분해가 약 두 배로 늘고, 2개 미만의 경고는 그대로입니다. [하중 경로](packages/galerkin/cohesive_zone3d.md#풀이).
