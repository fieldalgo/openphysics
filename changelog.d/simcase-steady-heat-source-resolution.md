# Added

## English

- `simcase`: **steady heat documents warn when a heated layer is too thin for its elements (`W-SOURCE-RESOLUTION`).** A heated layer one element thick lost the temperature rise inside it without notice: 7.3 K instead of 10.4 K in one case. `thermal.steady2d` and `thermal.steady3d` now name the region and the element size that holds the rise. The solutions do not change. [Page](docs/packages/simcase/thermal_regions2d.md#heat-generated-in-a-thin-layer).

## 한국어

- `simcase`: **정상 열 문서가 요소에 비해 너무 얇은 발열층을 경고합니다(`W-SOURCE-RESOLUTION`).** 요소 하나 두께인 발열층은 층 안의 온도 상승을 아무 말 없이 잃었습니다. 한 사례에서는 10.4 K 대신 7.3 K였습니다. 이제 `thermal.steady2d`와 `thermal.steady3d`가 그 영역과, 상승을 담을 요소 크기를 알립니다. 해는 바뀌지 않습니다. [문서](packages/simcase/thermal_regions2d.md#얇은-층에서-생기는-열).
