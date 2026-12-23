# Fixed

## English

- galerkin: **a transient species run with output times below zero ends.** `solve_species_transport` compared t with target·(1 − 1e-14), which lies above a negative target, so time = [−1, −0.5, 0, 0.5] never ended. The end test is now relative to the times' magnitude and span.

## 한국어

- galerkin: **출력 시각이 0보다 작은 과도 화학종 계산이 끝납니다.** `solve_species_transport`는 t를 target·(1 − 1e-14)와 비교했는데, 이 값은 음의 목표 시각보다 커서 time = [−1, −0.5, 0, 0.5]가 끝나지 않았습니다. 이제 끝 판정은 시각의 크기와 구간에 대한 상대값입니다.
