# Changed

## English

- `galerkin`: **3D transient eddy-current solves factor faster and in less memory.** Without circuit rows the step matrices, and the Newton matrices of saturable iron, are symmetric; on all but small and thin meshes they are now factored with diagonal pivots in a nested-dissection order made once from the mesh positions. A sphere in a stepped field with 22,478 edges went from 257 to 18 s over 200 steps, and one factorization of 46,329 unknowns from 95 to 20 million entries. Results change by rounding (at most `1.7e-11` of the largest value in the tests). A factor that fails its pivot test or check solve is made again as before. Small and thin meshes, conductors driven by a current and coils driven by a voltage keep the previous factor and the same bits. [3D transient eddy currents](docs/packages/galerkin/transient_eddy_current_3d.md).

## 한국어

- `galerkin`: **3D 과도 와전류 풀이가 더 빨리, 더 적은 메모리로 인수분해됩니다.** 회로 행이 없으면 걸음 행렬과 포화 철의 뉴턴 행렬은 대칭입니다. 작거나 얇은 메시가 아니면 이제 메시 위치로 한 번 만든 중첩 분할 순서와 대각 피벗으로 인수분해합니다. 모서리 22,478개인 계단 자기장 속 구의 200걸음이 257초에서 18초로, 미지수 46,329개의 인수분해 하나가 9,500만에서 2,000만 성분으로 줄었습니다. 결과는 반올림만큼 바뀝니다(시험에서 가장 큰 값의 `1.7e-11` 이하). 피벗 검사나 확인 풀이에서 떨어진 인수분해는 이전 방식으로 다시 합니다. 작거나 얇은 메시, 전류로 구동하는 도체, 전압으로 구동하는 코일은 이전의 인수분해와 비트를 그대로 둡니다. [3D 과도 와전류](packages/galerkin/transient_eddy_current_3d.md).
