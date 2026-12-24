# Fixed

## English

- `simcase`, `galerkin`: **a periodic cell whose mesh is too coarse for its tensor is told.** The homogenization documents gave an effective stiffness or conductivity up to 26 % too high, and more with almost touching circles, without a word about the mesh, and a shear modulus of thin walls more. The run now estimates the error of the tensor and of the moduli in its inverse from its own solution and warns with `W-CELL-MESH` above 3 %, with an element size to try. The numbers are unchanged. `galerkin.stress_recovery.recovered_cell_tensor` gives the tensor without the estimated error of its linear cells, and `recovered_cell_expansion` the thermal expansion of a 3D cell. A 3D elastic cell is judged by its conductivity and expansion too. [The mesh warning](docs/packages/simcase/homogenization.md#the-mesh-warning).

## 한국어

- `simcase`, `galerkin`: **메시가 텐서에 비해 너무 성긴 주기 셀을 알립니다.** 유효 물성 문서는 유효 강성이나 전도도를 최대 26 %, 거의 닿은 원에서는 그보다 크게, 얇은 벽의 전단 계수도 더 크게 틀리면서 메시를 말하지 않았습니다. 이제 실행이 자기 풀이에서 텐서와 그 역행렬에 있는 계수의 오차를 어림해 3 %를 넘으면 `W-CELL-MESH`로 알리고, 써 볼 요소 크기를 적습니다. 값은 그대로입니다. `galerkin.stress_recovery.recovered_cell_tensor`는 1차 셀의 어림 오차를 뺀 텐서를, `recovered_cell_expansion`은 3D 셀의 열팽창을 줍니다. 3D 탄성 셀은 전도도와 열팽창도 봅니다. [메시 경고](packages/simcase/homogenization.md#메시-경고).
