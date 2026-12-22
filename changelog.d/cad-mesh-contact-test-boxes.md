# Changed

## English

- CAD meshing: **finding which face pieces lie in a contact asks only the touching bodies whose exact box, grown by twice their tolerance, holds the piece's point.** A point outside that box cannot be on the body's boundary, so the answers and the meshes are unchanged; a body touching many others (the substrate or die of a flip-chip package) no longer asks every neighbour about every piece.

## 한국어

- CAD 메시: **면 조각이 접촉에 있는지 찾을 때, 정확한 상자를 허용오차의 두 배만큼 키운 상자가 조각의 점을 담는 맞닿은 바디에만 묻습니다.** 그 상자 밖의 점은 바디의 경계 위에 있을 수 없으므로 답과 메시는 바뀌지 않습니다. 다른 바디와 많이 맞닿은 바디(플립칩 패키지의 기판이나 다이)가 더 이상 모든 조각마다 모든 이웃에 묻지 않습니다.
