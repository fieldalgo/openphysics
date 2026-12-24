# Changed

## English

- `meshloom`: **boards and other parts with large flat faces take less time.** Smoothing moves points along flat faces and edges; it now judges a new place by the shape of its tetrahedra first and makes the exact tests only for places that pass. Meshes are the same to the last bit. On a board with 400 packages (395,564 tetrahedra) the smoothing step took 12 s instead of 28 s on one core.

## 한국어

- `meshloom`: **기판처럼 넓은 평면이 있는 부품의 메시 시간이 줄었습니다.** 메시를 고르게 다듬을 때 평면과 모서리 위의 점을 옮기는데, 이제 새 자리의 사면체 모양을 먼저 보고, 통과한 자리만 정확한 검사를 합니다. 메시는 마지막 비트까지 같습니다. 패키지 400개를 올린 기판(사면체 395,564개)에서 다듬는 단계가 코어 하나에서 28초 대신 12초 걸렸습니다.
