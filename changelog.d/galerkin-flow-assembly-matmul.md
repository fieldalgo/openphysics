# Changed

## English

- `galerkin`: **faster element assembly of the 2D Taylor–Hood flow engines.**
  - Affected: Stokes, Navier–Stokes, transient Navier–Stokes, and the conjugate-heat and level-set flows built on
    them.
  - The element contractions (viscous and divergence blocks, body-force load, convection matrix and its Newton part,
    the velocity fields at the quadrature points, the transient mass matrix) are now batched matrix products instead
    of multi-operand `einsum` calls. The arithmetic is the same; only the order of summation changes.
  - The element arrays equal the earlier forms within 1e-14 relative. Solved velocities and pressures of three
    reference runs equal them within 2.4e-14.
  - On a 1800-triangle Kovasznay mesh, a steady solve takes 1.47 s instead of 2.92 s, and a transient step 0.37 s
    instead of 0.73 s.

## 한국어

- `galerkin`: **2D Taylor–Hood 유동 엔진의 요소 조립이 빨라짐.**
  - 해당 엔진: Stokes, Navier–Stokes, 과도 Navier–Stokes, 그리고 이들 위의 공액 열전달과 레벨셋 유동.
  - 요소 축약(점성 블록과 발산 블록, 체적력 하중, 대류 행렬과 그 Newton 부분, 구적점의 속도장, 과도 질량 행렬)을 여러
    피연산자의 `einsum` 대신 묶음 행렬곱으로 계산합니다. 산술은 같고 더하는 순서만 바뀝니다.
  - 요소 배열은 이전 형태와 상대 1e-14 안에서 같고, 기준 실행 세 개의 속도와 압력은 2.4e-14 안에서 같습니다.
  - 삼각형 1800개의 Kovasznay 격자에서 정상 풀이는 2.92 s 대신 1.47 s, 과도 한 단계는 0.73 s 대신 0.37 s 걸립니다.
