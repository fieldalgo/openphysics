# Changed

## English

- `galerkin`: **internal only:** the steady Navier–Stokes system (the mass density on the Taylor–Hood Stokes system, the convection operator, its Newton part and the normalized residual) moved unchanged from `galerkin.navier_stokes` to the new package-private `_navier_stokes_common`, so that a second Navier–Stokes solver can build on it without reading another module's private names. Results are unchanged. [Architecture](docs/architecture.md#inside-galerkin-core-physics-and-coupling).

## 한국어

- `galerkin`: **내부 정리만:** 정상 Navier–Stokes 계(Taylor–Hood Stokes 계 위의 밀도, 대류 연산자와 그 Newton 부분, 정규화 잔차)를 `galerkin.navier_stokes`에서 새 패키지 비공개 `_navier_stokes_common`으로 그대로 옮겼습니다. 두 번째 Navier–Stokes 솔버가 다른 모듈의 비공개 이름을 읽지 않고 그 위에 설 수 있게 하려는 것입니다. 결과는 바뀌지 않았습니다. [아키텍처](architecture.md#galerkin-안-core-physics-coupling).
