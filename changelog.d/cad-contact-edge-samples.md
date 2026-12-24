# Fixed

## English

- The CAD worker samples an edge that two touching bodies each compute on their own once, where the two copies'
  samples lie within the edges' tolerances of each other: a part's copy cut into a plate, with the part in the hole,
  was refused `surface` (the plate's top edge across a torus band sampled twice, 5.8e-5 mm apart, giving needle
  triangles of 1e-5 degrees) and now meshes. A ledge of 1e-4 mm between two blocks keeps both its edges. A split
  point that lands on a triangle's third corner no longer leaves two triangles with a repeated corner.

## 한국어

- 맞닿은 두 몸체가 각자 계산한 같은 모서리를, 두 사본의 샘플이 모서리 허용차 안에 있으면 CAD 작업기가 한 번만
  샘플링합니다. 판을 부품의 사본으로 자르고 그 구멍에 부품을 둔 모델은 `surface`로 거부되었습니다(원환 띠를
  가로지르는 판 윗면 모서리가 5.8e-5 mm 떨어진 채 두 번 샘플링되어 1e-5도의 바늘 삼각형이 생김). 이제는 메시가
  됩니다. 두 블록 사이의 1e-4 mm 턱은 두 모서리를 모두 지킵니다. 분할점이 삼각형의 세 번째 꼭짓점에 떨어져도 같은
  꼭짓점을 두 번 가진 삼각형 둘이 남지 않습니다.
