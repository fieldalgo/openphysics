# Fixed

## English

- `galerkin.cohesive_zone2d`, `galerkin.cohesive_zone3d`: on interfaces with fewer than 2 elements across the softening zone a load step could stop or end in another equilibrium, depending on the processor and on the number of load steps. In 112 random 2D models of that kind, each solved in 1, 4 and 12 steps, 32 of 336 loads were wrong. The path is now followed, and two recorded loads of the coarsest 3D mesh are corrected (by 1.6 % and 7.0 %); the warning about coarse interfaces stays. [Load path](docs/packages/galerkin/cohesive_zone3d.md#solution).

## 한국어

- `galerkin.cohesive_zone2d`, `galerkin.cohesive_zone3d`: 연화 영역의 요소가 2개보다 적은 계면에서 하중 단계가 멈추거나 다른 평형으로 갈 수 있었고, 이는 프로세서와 하중 단계 수에 따라 달랐습니다. 그런 무작위 2D 모델 112개를 1, 4, 12단계로 풀었을 때 하중 336개 가운데 32개가 틀렸습니다. 이제 경로를 따라가며, 가장 성긴 3D 메시에 기록한 하중 둘을 바로잡았습니다(1.6 %, 7.0 %). 성긴 계면 경고는 그대로입니다. [하중 경로](packages/galerkin/cohesive_zone3d.md#풀이).
