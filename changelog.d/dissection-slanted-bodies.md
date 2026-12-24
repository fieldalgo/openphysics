# Changed

## English

- `galerkin`: **Bars, plates and blocks that lie aslant in space are factored as fast as those along the coordinate axes.** The nested-dissection order of the 3D solvers now measures and cuts a mesh along the body's own axes. A bar turned by 40° was taken for a thick body and could take up to 1.9 times as long as with the previous factor. Meshes along the axes keep their order and the same bits; the results of slanted ones change by rounding.

## 한국어

- `galerkin`: **비스듬히 놓인 막대, 판, 덩어리도 좌표축에 나란한 것만큼 빨리 분해됩니다.** 3D 풀이의 중첩 분할 순서가 이제 물체 자신의 축을 따라 메시를 재고 자릅니다. 전에는 40° 돌린 막대를 두꺼운 물체로 보아, 이전 분해보다 최대 1.9배 오래 걸릴 수 있었습니다. 축에 나란한 메시는 순서와 비트가 그대로이고, 비스듬한 메시의 결과는 반올림만큼 바뀝니다.
