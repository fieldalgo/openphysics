# Fixed

## English

- `galerkin`: **the 3D Maxwell page and the refusal of `solver="gmres"` give the present cost of the direct solve.** Since that solve factors in a nested-dissection order, the old figures made `solver="gmres"` look better than it is. Measured again on a guide with two driven ports, the direct solve is 2 to 5 times faster wherever it fits (221,712 free edges: 81 s and 3.4 GiB against 156 s and 2.0 GiB). The option is for closed guides whose direct factor does not fit: 756,888 free edges took 1,004 s and 7.4 GiB, and the direct solve passed 13 GiB. Only the figures in the message change; no result does. [Iterative solver](docs/packages/galerkin/maxwell3d.md#iterative-solver-gmres).

## 한국어

- `galerkin`: **3D Maxwell 문서와 `solver="gmres"`의 거부 메시지가 지금의 직접 풀이 비용을 알려 줍니다.** 직접 풀이가 중첩 분할 순서로 분해하게 된 뒤로, 옛 수치는 `solver="gmres"`를 실제보다 좋아 보이게 했습니다. 두 포트를 구동한 도파관에서 다시 재 보니, 메모리에 들어가는 크기에서는 직접 풀이가 2–5배 빠릅니다(자유 변 221,712개: 81 s·3.4 GiB 대 156 s·2.0 GiB). 이 옵션은 직접 분해가 메모리에 들어가지 않는 닫힌 도파관용입니다. 자유 변 756,888개를 1,004 s·7.4 GiB에 풀었고, 직접 풀이는 13 GiB를 넘었습니다. 메시지의 수치만 바뀌고 결과는 바뀌지 않습니다. [반복 풀이](packages/galerkin/maxwell3d.md#반복-풀이gmres).
