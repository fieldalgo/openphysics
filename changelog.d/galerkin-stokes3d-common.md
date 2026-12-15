# Changed

## English

- `galerkin`: **internal only:** the 3D Taylor–Hood Stokes system (quadrature, the viscous and divergence matrices, body and traction loads, prescribed velocities, the shared input checks and the flow-rate and wall-shear summaries) moved unchanged from `galerkin.stokes3d` to the new package-private `_stokes3d_common`, so that a second 3D flow solver can build on it without reading another module's private names. Results are byte-identical. [Architecture](docs/architecture.md#inside-galerkin-core-physics-and-coupling).

## 한국어

- `galerkin`: **내부 정리만:** 3D Taylor–Hood Stokes 계(구적, 점성·발산 행렬, 체적·traction 하중, 속도 지정, 공통 입력 검사, 유량·벽 전단 요약)를 `galerkin.stokes3d`에서 새 패키지 비공개 `_stokes3d_common`으로 그대로 옮겼습니다. 두 번째 3D 유동 솔버가 다른 모듈의 비공개 이름을 읽지 않고 그 위에 설 수 있게 하려는 것입니다. 결과는 바이트 단위로 같습니다. [아키텍처](architecture.md#galerkin-안-core-physics-coupling).
