# Added

## English

- 3D electrostatics and its capacitance matrix take `solver="amg-pcg"`, an iterative solve without a factorization (optional PyAMG, `galerkin[amg]`), and `em.electrostatics3d` documents take it as `solver`, with up to 1,500,000 mesh nodes instead of 100,000. The default is unchanged. [Usage](docs/packages/galerkin/electrostatics_3d.md#iterative-solve-amg-pcg).

## 한국어

- 3D 정전 해석과 정전용량 행렬에서 분해하지 않는 반복 풀이 `solver="amg-pcg"`를 고를 수 있습니다(선택 설치 PyAMG, `galerkin[amg]`). `em.electrostatics3d` 문서에서는 `solver` 키로 고르며, 메시 절점 한도가 100,000개에서 1,500,000개로 늘어납니다. 기본값은 그대로입니다. [사용법](packages/galerkin/electrostatics_3d.md#반복-풀이-amg-pcg).
