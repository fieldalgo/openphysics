# Fixed

## English

- `simcase`: **steady Joule documents say when their mesh is too coarse for the heat of the current.** Two elements along a bar between cold ends gave up to 20 % too much current, and in 3D a peak rise up to 25 % off, in silence. `joule.steady2d`, `joule.temperature2d` and `joule.steady3d` now warn with `W-SOURCE-RESOLUTION` and `W-CONDUCTIVITY-RESOLUTION`, give the element size to use, and take `accept`. Wires cooled along their sides are told too. The results are unchanged. Close to thermal runaway the warnings are not enough. [Meshes too coarse for the heat of the current](docs/packages/simcase/electric_joule.md#meshes-too-coarse-for-the-heat-of-the-current).

## 한국어

- `simcase`: **정상 Joule 문서가 전류의 열에 견주어 메시가 너무 거칠면 알립니다.** 양 끝이 찬 막대를 요소 둘로 풀면 전류가 최대 20 % 많았고 3D에서는 최고 온도 상승이 최대 25 % 틀렸는데 말이 없었습니다. 이제 `joule.steady2d`, `joule.temperature2d`, `joule.steady3d`가 `W-SOURCE-RESOLUTION`과 `W-CONDUCTIVITY-RESOLUTION`으로 경고하고 쓸 요소 크기를 주며 `accept`를 받습니다. 옆면이 식는 전선도 알립니다. 결과는 그대로입니다. 열폭주에 가까우면 이 경고로 부족합니다. [전류의 열에 견주어 너무 거친 메시](packages/simcase/electric_joule.md#전류의-열에-견주어-너무-거친-메시).
