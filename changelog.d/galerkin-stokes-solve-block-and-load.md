# Changed

## English

- `galerkin`: **the Taylor–Hood Stokes solve can take a replacement velocity block and load.** The package-private Stokes system's `solve(matrix=None, load=None)` keeps its arithmetic by default and lets a solver that linearizes about the Stokes system (steady Navier–Stokes, next) pass its own velocity block and load. No public API or result changes.

## 한국어

- `galerkin`: **Taylor–Hood Stokes 풀이가 속도 블록과 하중을 바꿔 받을 수 있습니다.** 패키지 내부 Stokes 계의 `solve(matrix=None, load=None)`는 기본값에서 산술이 같고, Stokes 계를 기준으로 선형화하는 풀이(뒤이은 정상 Navier–Stokes)가 자기 속도 블록과 하중을 넘길 수 있게 합니다. 공개 API와 결과는 바뀌지 않습니다.
