# Changed

## English

- `galerkin`: **large eddy-current solves factor faster.** Circuit-coupled 3D runs prefer diagonal pivots from 2,000 unknowns on (1.3 s to 0.24 s at 11,000), moving conductors take the minimum-degree order (5.6 s to 1.0 s at 34,000), and so do 2D solves from 10,000 nodes on (1.7 s to 0.5 s at 48,000). The results differ from before by rounding, by at most 6.8e-10 of the largest value in the tests.

## 한국어

- `galerkin`: **큰 와전류 풀이가 더 빨리 분해됩니다.** 회로와 결합한 3D 풀이는 미지수 2,000개부터 대각 피벗을 먼저 쓰고(11,000개에서 1.3 → 0.24초), 움직이는 도체는 최소 차수 순서를 쓰며(34,000개에서 5.6 → 1.0초), 2D 풀이도 절점 10,000개부터 그렇게 합니다(48,000개에서 1.7 → 0.5초). 결과는 반올림만큼 달라지고, 시험에서는 가장 큰 값의 6.8e-10 이하입니다.
