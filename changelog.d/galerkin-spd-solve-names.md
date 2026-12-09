# Changed

## English

- `galerkin`: **internal only:** the power-of-two scaling, entry check and preconditioned conjugate gradients of the package-private `_spd_solve` are its public names `exponent`, `enterable` and `pcg`, so the curl-curl iteration of the 3D magnetic solvers uses them without another module's private names. Results are unchanged. [Architecture](docs/architecture.md#inside-galerkin-core-physics-and-coupling).

## 한국어

- `galerkin`: **내부 정리만:** 패키지 비공개 `_spd_solve`의 2의 거듭제곱 크기 조정, 진입 검사, 전처리 켤레 기울기법을 공개 이름 `exponent`, `enterable`, `pcg`로 두었으므로, 3D 자기 솔버의 curl-curl 반복이 다른 모듈의 비공개 이름 없이 이것을 씁니다. 결과는 바뀌지 않았습니다. [아키텍처](architecture.md#galerkin-안-core-physics-coupling).
