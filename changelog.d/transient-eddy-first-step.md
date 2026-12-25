# Changed

## English

- `galerkin`, `simcase`: **large 3D transient eddy-current solves with BDF2 make one factorization instead of two.** The one or two backward-Euler steps before BDF2 had a factorization of their own; they are now solved by conjugate gradients with BDF2's factor, to a backward error at most twice that of a direct solve, or else factored as before. A document with 230,504 unknowns and 20 steps takes 252 s instead of 413–423 s, in the same memory. This applies to linear direct solves without circuit rows on meshes of about ten cells a side and more. Their results change by rounding, at most 1e-12 of the largest value in the tests; all others keep every bit. [Time integration](docs/packages/galerkin/transient_eddy_current_3d.md#formulation).

## 한국어

- `galerkin`, `simcase`: **BDF2를 쓰는 큰 3D 과도 와전류 풀이가 인수분해를 두 번이 아니라 한 번 합니다.** BDF2 앞의 후진 Euler 한두 걸음은 따로 인수분해했습니다. 이제 BDF2의 인수분해로 전처리한 켤레 기울기로 풉니다. 후방 오차는 직접 풀이의 두 배 안이고, 그렇지 않으면 전처럼 인수분해합니다. 미지수 230,504개, 20걸음인 문서가 같은 메모리로 413~423초에서 252초로 줄었습니다. 한 변이 열 칸쯤 이상인 메시에서 회로의 행이 없는 선형 직접 풀이에 적용합니다. 그 결과는 반올림만큼, 시험에서 가장 큰 값의 1e-12 이하로 바뀌고, 다른 풀이는 비트까지 같습니다. [시간 적분](packages/galerkin/transient_eddy_current_3d.md#정식화).
