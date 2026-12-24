# Added

## English

- `simcase`: `mechanics.elasticity3d` and `mechanics.thermoelastic3d` documents take `preconditioner: "amg"`, galerkin's algebraic multigrid for the iterations of a large solve (optional PyAMG, `galerkin[amg]`). It solves large slender models that the default refuses, and halves the time of a heated cube of 1,497,780 unknowns (651 to 311 s) at 6.9 GiB instead of 3.7. The default is unchanged. [Usage](docs/packages/simcase/mechanics_elasticity3d.md#large-models-and-the-amg-preconditioner).

## 한국어

- `simcase`: `mechanics.elasticity3d`와 `mechanics.thermoelastic3d` 문서가 `preconditioner: "amg"`를 받습니다. 큰 풀이의 반복에 galerkin의 대수 다중격자를 쓰는 선택입니다(선택 설치 PyAMG, `galerkin[amg]`). 기본값이 거부하는 크고 가는 모델을 풀며, 미지수 1,497,780개인 가열한 정육면체의 시간이 절반이 됩니다(651 → 311초). 최대 메모리는 3.7에서 6.9 GiB로 늘어납니다. 기본값은 그대로입니다. [사용법](packages/simcase/mechanics_elasticity3d.md#큰-모델과-amg-전처리).
