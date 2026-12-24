# Changed

## English

- Tests: **the ten-node cube's AMG iteration bound is 129 instead of 202.** With the two-level cycle the cube takes 117 iterations on every one of the eight OpenBLAS kernel and thread configurations, so its bound, `ceil(1.1 x` the largest`)` as for every other case of `tests/galerkin/test_elasticity3d_amg.py`, is 129. The bound is tighter: a cycle that lost its coarse step would no longer pass. [Elasticity 3D](docs/packages/galerkin/elasticity3d.md).

## 한국어

- 시험: **10절점 정육면체의 AMG 반복 상한이 202에서 129가 됩니다.** 두 단계 순환에서 이 정육면체는 OpenBLAS 커널과 스레드의 여덟 구성 모두에서 117번 반복하므로, `tests/galerkin/test_elasticity3d_amg.py`의 다른 모든 경우처럼 `ceil(1.1 x` 가장 큰 값`)`인 상한은 129입니다. 상한이 더 엄격해졌습니다: 굵은 단계를 잃은 순환은 더 이상 통과하지 못합니다. [탄성 3D](packages/galerkin/elasticity3d.md).
