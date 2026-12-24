# Changed

## English

- `galerkin`: **large 2D eddy-current solves factor faster.** From 10,000 free nodes on they take SuperLU's minimum-degree order (1.7 s to 0.5 s at 48,000 unknowns). The results differ from before by rounding.

## 한국어

- `galerkin`: **큰 2D 와전류 풀이가 더 빨리 분해됩니다.** 자유 절점 10,000개부터 SuperLU의 최소 차수 순서를 씁니다(미지수 48,000개에서 1.7 → 0.5초). 결과는 반올림만큼 달라집니다.
