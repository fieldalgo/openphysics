# Fixed

## English

- `simcase`: **a periodic cell whose mesh is too coarse for its tensor is told.** The homogenization documents gave an effective stiffness or conductivity up to 26 % too high, and more with almost touching circles, without a word about the mesh. The run now estimates the error from its own solution and warns with `W-CELL-MESH` above 3 %, with an element size to try. The numbers are unchanged. [The mesh warning](docs/packages/simcase/homogenization.md#the-mesh-warning).

## 한국어

- `simcase`: **메시가 텐서에 비해 너무 성긴 주기 셀을 알립니다.** 유효 물성 문서는 유효 강성이나 전도도를 최대 26 %, 거의 닿은 원에서는 그보다 크게 틀리면서 메시를 말하지 않았습니다. 이제 실행이 자기 풀이에서 오차를 어림해 3 %를 넘으면 `W-CELL-MESH`로 알리고, 써 볼 요소 크기를 적습니다. 값은 그대로입니다. [메시 경고](packages/simcase/homogenization.md#메시-경고).
