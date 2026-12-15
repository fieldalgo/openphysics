# Changed

## English

- `simcase`: **The CAD contract raises the structural direct solver's fill estimate to cover compact bodies.** The fill is now the largest of 1.62 × n^1.65, 0.94 × n^1.733 and 0.49 × n^1.789, n the free unknowns, so that a cube measured with the direct path forced is covered with the same 0.95 margin as the slab. No value decreases; the memory advice it feeds refuses nothing.

## 한국어

- `simcase`: **CAD 계약이 조밀한 바디를 덮도록 구조 직접 풀이기의 채움 추정을 올립니다.** 채움은 이제 1.62 × n^1.65, 0.94 × n^1.733, 0.49 × n^1.789 가운데 가장 큰 것이며(n은 자유 미지수), 직접 경로를 강제해 잰 정육면체를 슬래브와 같은 여유 0.95로 덮습니다. 어떤 값도 줄지 않으며, 이것이 들어가는 메모리 조언은 아무것도 거부하지 않습니다.
