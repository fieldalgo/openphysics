# Fixed

## English

- `simcase`: **a moisture uptake that the mesh does not resolve yet is told.** Just after a sudden exposure `moisture.transient3d` and `mechanics.hygrothermal3d` gave an uptake up to 31 times too high, and swelling forces and curvature up to 4 times, without a word where the elements were larger than the depth the moisture had reached. The run now warns with `W-EXPOSURE-MESH`, naming the study times, an estimate of the excess and the element size they need. A `maximum_step` that is too long is told with `W-STEP-UNBOUNDED`. The numbers are unchanged. [Moisture and swelling](docs/packages/simcase/moisture3d.md#keys).

## 한국어

- `simcase`: **메시가 아직 풀지 못한 수분 흡수량을 알립니다.** 갑작스런 노출 직후, 요소가 수분이 들어간 깊이보다 크면 `moisture.transient3d`와 `mechanics.hygrothermal3d`의 흡수량이 말없이 최대 31배, 팽윤의 힘과 곡률이 최대 4배로 나왔습니다. 이제 `W-EXPOSURE-MESH`가 해당하는 저장 시각과 어림한 초과, 필요한 요소 크기를 알립니다. 너무 긴 `maximum_step`은 `W-STEP-UNBOUNDED`로 알립니다. 값은 그대로입니다. [수분과 팽윤](packages/simcase/moisture3d.md#키).
