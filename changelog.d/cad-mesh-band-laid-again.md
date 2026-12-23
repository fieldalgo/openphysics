# Fixed

## English

- CAD meshing: **a cone or sphere face whose lattice gives a triangle under the lattice's 15 degrees is laid again before the mesh is refused, and every other face is sampled as before, to the bit.** The face is laid again at twice the median piece of its boundary. If it is still under 15 degrees, it is laid again with its rims sampled alike: no rim at more than twice a neighbour's finer step. A planar face beside such a rim then samples its other circles alike too, so a thin wall between two circles keeps its section. A narrow cone band under a small fillet (from the public NIST FTC-07 face 657) was refused at 9.2 degrees; it now meshes at the default curve tolerance and at 0.01 and 0.005 mm. A model none of whose faces is refused for this angle is sampled exactly as before; if no new laying brings every such face within the angle, the model is answered as before too.

## 한국어

- CAD 메시: **격자가 격자의 15도보다 작은 삼각형을 주는 원뿔이나 구 면은 메시를 거부하기 전에 다시 놓고, 다른 면은 모두 전과 비트까지 같게 나눕니다.** 그 면은 경계 조각 중앙값의 두 배 간격으로 다시 놓습니다. 그래도 15도보다 작으면 테두리를 같게 나눠 다시 놓습니다: 어떤 테두리도 이웃의 더 촘촘한 간격의 두 배를 넘지 않습니다. 이때 그런 테두리 옆의 평면 면은 다른 원도 같게 나눠, 두 원 사이의 얇은 벽이 단면을 지킵니다. 작은 필렛 아래의 좁은 원뿔 띠(공개 NIST FTC-07 면 657에서 가져옴)는 9.2도로 거부되었으나, 이제 기본 곡선 허용오차와 0.01, 0.005 mm에서 메시됩니다. 이 각 때문에 거부되는 면이 없는 모델은 전과 똑같이 나뉩니다. 새로 놓아도 그런 면이 모두 각 안에 들지 않으면, 그 모델도 전과 같은 답을 받습니다.
