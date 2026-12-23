# Fixed

## English

- CAD meshing: **the rims of a lattice face of revolution are sampled alike when a neighbour samples one of them far finer.** When a neighbour samples a rim of a face at under a third of the face's own step for it, every rim of the face is sampled at no more than twice that step. A cone band under a small fillet (the public NIST FTC-07 faces 657 and 1406) kept its upper rim at its own coarse step beside rows at the fillet's fine spacing, and was refused for triangles under 15 degrees at that rim (14.3 degrees on face 1406, 6.4 to 12 degrees on a synthetic band at fine curve tolerances); it now meshes at the default tolerance and at 0.01 and 0.005 mm. No other mesh changes.

## 한국어

- CAD 메시: **이웃이 테두리 하나를 훨씬 잘게 나누면, 회전면 격자 면의 테두리들을 같게 나눕니다.** 이웃이 면의 테두리를 그 면 자신의 간격의 3분의 1보다 잘게 나누면, 그 면의 모든 테두리를 그 간격의 두 배 이하로 나눕니다. 작은 필렛 아래의 원뿔 띠(공개 NIST FTC-07 면 657과 1406)는 위 테두리를 자기의 굵은 간격으로 둔 채 그 아래에 필렛의 촘촘한 간격으로 행이 놓여, 그 테두리에서 15도보다 작은 삼각형 때문에 거부되었습니다(면 1406에서 14.3도, 곡선 허용오차가 작은 합성 띠에서 6.4~12도). 이제 기본 허용오차와 0.01, 0.005 mm에서 메시됩니다. 다른 메시는 바뀌지 않습니다.
