# Changed

## English

- `galerkin.solve_steady_heat_3d` (and so `thermal.steady3d` and the heat stage of `joule.steady3d`) solves systems of more than 10,000 free unknowns without thermal contact by conjugate gradients with a diagonal preconditioner, accepted by a correction on the recomputed residual (at most 1e-10 of the largest temperature increment); when the iteration is not accepted the solve is the direct one, as before. At or below 10,000 unknowns, with thermal contact and on the shape-derivative path the direct solve and its results are unchanged, bit for bit. On card 1 at 476,892 tetrahedra the solve took 5.2 s instead of 76 s (one machine, 2026-12-01), and an accepted iteration needs no factorization (2.7 GB there). Above the threshold results are the same bits only on the same machine, library versions and thread count. The iteration is entered only when every diagonal entry of the system is at least 2^-960; smaller ones take the direct solve as before. A document that the direct factorization refused at its heat-balance check is now solved (a 485,376-tetrahedron stack with a 0.001 W/(m K) layer); none that solved before is refused.

## 한국어

- `galerkin.solve_steady_heat_3d`(따라서 `thermal.steady3d`와 `joule.steady3d`의 열 단계)는 열접촉이 없고 자유 미지수가 10,000개를 넘는 계를 대각 전처리 켤레기울기법으로 풀고, 다시 계산한 잔차에 대한 보정(가장 큰 온도 증분의 1e-10 이하)으로 그 결과를 받아들입니다. 반복법이 받아들여지지 않으면 이전과 같이 직접 풀이로 풉니다. 미지수 10,000개 이하, 열접촉이 있는 경우, 형상 미분 경로에서는 직접 풀이와 그 결과가 비트 단위로 그대로입니다. 사면체 476,892개의 카드 1에서 풀이 시간이 76 s에서 5.2 s로 줄었고(한 대의 장비, 2026-12-01), 받아들여진 반복법에는 분해(거기서 2.7 GB)가 필요 없습니다. 문턱 위의 결과는 같은 장비·라이브러리 버전·스레드 수에서만 비트가 같습니다. 계의 모든 대각 항이 2^-960 이상일 때에만 반복법에 들어가며, 그보다 작으면 이전과 같이 직접 풀이로 풉니다. 직접 분해가 열수지 검사에서 거부하던 문서 하나가 이제 풀립니다(0.001 W/(m K) 층이 있는 사면체 485,376개 스택). 이전에 풀리던 문서 중 거부되는 것은 없습니다.
