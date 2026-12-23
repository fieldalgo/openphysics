# Added

## English

- `meshloom`: **`cylinder_side` and `via_in_slab` take `aligned_rings=True`.** It gives a cylinder side whose triangles are all parallel to the axis: every ring is at the same directions, and the quads are cut along alternating diagonals. A body meshed so can translate along its axis. The default output is unchanged bit for bit. The worst minimum dihedral angle is 0.93 to 1.16 times the default's on four tested vias, but 0.68, 0.37 and 0.10 on three (h = 0.05, h = 0.07, and `chord_height=1e-3`), where slivers remain. [meshloom](docs/packages/meshloom/overview.md).

## 한국어

- `meshloom`: **`cylinder_side`와 `via_in_slab`이 `aligned_rings=True`를 받습니다.** 모든 삼각형이 축에 평행한 원통 옆면을 만듭니다. 모든 고리를 같은 방향에 두고, 사각형을 번갈아 가는 대각선으로 자릅니다. 이렇게 메시한 물체는 축 방향으로 병진할 수 있습니다. 기본 출력은 비트 단위로 바뀌지 않습니다. 최악 최소 이면각은 시험한 via 네 개에서 기본값의 0.93~1.16배지만, 세 경우(h = 0.05, h = 0.07, `chord_height=1e-3`)에서는 0.68배, 0.37배, 0.10배이고 sliver가 남습니다. [meshloom](packages/meshloom/overview.md).
