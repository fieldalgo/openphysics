# Changed

## English

- `simcase`: **The CAD contract states what the per-path memory advice uses before and after meshing.** Before meshing the free unknowns are bounded by the node estimate, and a structural model above 10 000 bounded unknowns is shown the larger of the direct and iterative terms, which overstates; after meshing the real counts and solver path are used.

## 한국어

- `simcase`: **CAD 계약이 경로별 메모리 조언이 메시 전과 뒤에 무엇을 쓰는지 적습니다.** 메시 전에는 자유 미지수를 절점 추정으로 위를 잡고, 그 상한이 10 000을 넘는 구조 모델에는 직접 항과 반복 항 가운데 큰 것을 보여 주어 크게 잡습니다. 메시 뒤에는 실제 수와 풀이기 경로를 씁니다.
