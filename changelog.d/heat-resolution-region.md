# Changed

## English

- `W-HEAT-RESOLUTION` names the region where the finer solve moves most and asks to give that region the advised size as its `element_size`, not the whole mesh: in a thin layer the whole mesh at that size can be far more triangles than the check or the run takes. See [a mesh that a finer one moves](docs/packages/simcase/thermal_regions2d.md#a-mesh-that-a-finer-one-moves).

## 한국어

- `W-HEAT-RESOLUTION`이 더 잘게 나눈 풀이가 가장 많이 움직인 자리의 영역 이름을 말하고, 권하는 크기를 메시 전체가 아니라 그 영역의 `element_size`로 주라고 합니다. 얇은 층에서는 메시 전체를 그 크기로 하면 검사나 실행이 받는 것보다 훨씬 많은 삼각형이 될 수 있습니다. [더 잘게 나눈 메시가 움직이는 풀이](packages/simcase/thermal_regions2d.md#더-잘게-나눈-메시가-움직이는-풀이)를 보십시오.
