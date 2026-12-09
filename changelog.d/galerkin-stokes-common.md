# Changed

## English

- `galerkin`: **internal only:** the Taylor–Hood Stokes system behind `galerkin.stokes` (element integrals, saddle-point assembly and solve, input checks, and the boundary flow and wall-shear summaries) moved unchanged to the new package-private `_stokes_common`, as `Stokes`, `refuse`, `vector_field` and `boundary_summaries`, so solvers built on the same system read it without another module's private names. `solve_stokes`, `StokesResult` and their results are unchanged. [Architecture](docs/architecture.md#inside-galerkin-core-physics-and-coupling).

## 한국어

- `galerkin`: **내부 정리만:** `galerkin.stokes` 뒤의 Taylor–Hood Stokes 계(요소 적분, 안장점 조립과 풀이, 입력 검사, 경계 유량과 벽 전단 요약)를 새 패키지 비공개 `_stokes_common`의 `Stokes`, `refuse`, `vector_field`, `boundary_summaries`로 그대로 옮겼으므로, 같은 계를 쓰는 솔버가 다른 모듈의 비공개 이름 없이 읽습니다. `solve_stokes`, `StokesResult`와 그 결과는 바뀌지 않았습니다. [아키텍처](architecture.md#galerkin-안-core-physics-coupling).
