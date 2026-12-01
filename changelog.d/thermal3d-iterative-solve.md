# Changed

## English

- `galerkin.solve_steady_heat_3d` (and so `thermal.steady3d` and the heat stage of `joule.steady3d`) solves systems of more than 10,000 free unknowns without thermal contact by conjugate gradients with a diagonal preconditioner, falling back to a symmetric-mode SuperLU factorization; at or below 10,000 unknowns the direct solve and its results are unchanged, bit for bit. On card 1 at 476,892 tetrahedra the solve took 4.1 s instead of 70 s and no longer needs 2.7 GB. Above the threshold results agree with the direct solve to 1e-10 of the temperature rise and are bit-reproducible only on the same machine, library versions and thread count. Some documents that the direct factorization refused at the heat-balance gate are now solved (one 485,376-tetrahedron stack: 1.26e-10 before, 1.4e-11 now); none that solved before is refused.

## 한국어

- `galerkin.solve_steady_heat_3d`(따라서 `thermal.steady3d`와 `joule.steady3d`의 열 단계)는 열접촉이 없고 자유 미지수가 10,000개를 넘는 계를 대각 전처리 켤레기울기법으로 풀고, 필요하면 대칭 모드 SuperLU 분해로 넘어갑니다. 미지수 10,000개 이하에서는 직접 풀이와 그 결과가 비트 단위로 그대로입니다. 사면체 476,892개의 카드 1에서 풀이 시간이 70 s에서 4.1 s로 줄었고 2.7 GB가 더는 필요하지 않습니다. 문턱 위의 결과는 직접 풀이와 온도 상승의 1e-10까지 일치하며, 같은 장비·라이브러리 버전·스레드 수에서만 비트 단위로 재현됩니다. 직접 분해가 열수지 검사에서 거부하던 문서 일부가 이제 풀립니다(사면체 485,376개 스택 하나: 이전 1.26e-10, 지금 1.4e-11). 이전에 풀리던 문서 중 거부되는 것은 없습니다.
