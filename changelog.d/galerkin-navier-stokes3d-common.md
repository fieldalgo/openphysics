# Changed

## English

- `galerkin`: **internal only:** the 3D Navier–Stokes system of `galerkin.navier_stokes3d` (the convection operator and its Newton part, the linear solves, the normalized residual and the mass-density input) moved unchanged to the new package-private `_navier_stokes3d_common`, so that a second 3D Navier–Stokes solver can build on it without reading another module's private names. Results are unchanged. [Architecture](docs/architecture.md#inside-galerkin-core-physics-and-coupling).

## 한국어

- `galerkin`: **내부 정리만:** `galerkin.navier_stokes3d`의 3D Navier–Stokes 계(대류 연산자와 그 Newton 부분, 선형 풀이, 정규화 잔차, 밀도 입력)를 새 패키지 비공개 `_navier_stokes3d_common`으로 그대로 옮겼습니다. 두 번째 3D Navier–Stokes 솔버가 다른 모듈의 비공개 이름을 읽지 않고 그 위에 설 수 있게 하려는 것입니다. 결과는 바뀌지 않았습니다. [아키텍처](architecture.md#galerkin-안-core-physics-coupling).
