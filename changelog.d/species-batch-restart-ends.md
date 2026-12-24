# Fixed

## English

- `galerkin`, `simcase`: **a steady 2D species solve with a fast reversible reaction no longer runs without end.** When the first root is negative, the solve restarts from a closed batch of the reactions; for some rate constants, round-off at the batch's equilibrium held its time steps near 2e-5 s on the way to 1e6 s. The batch now stops after 20,000 evaluations of the rates (`BATCH_EVALUATIONS`) and the solve starts from the composition reached. Solves that ended within them keep their bits. [2D species transport](docs/packages/galerkin/species_transport.md).

## 한국어

- `galerkin`, `simcase`: **빠른 가역 반응이 있는 2D 정상 화학종 해석이 끝없이 돌지 않습니다.** 처음 찾은 근이 음이면 반응만 있는 닫힌 회분에서 다시 시작하는데, 반응률 상수에 따라 평형 가까이에서 반올림이 시간 걸음을 2e-5 s쯤에 묶은 채 1e6 s까지 가려 했습니다. 이제 반응률을 20,000번(`BATCH_EVALUATIONS`) 계산하면 멈추고 그때의 조성에서 시작합니다. 그 안에 끝나던 해석은 비트까지 같습니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
