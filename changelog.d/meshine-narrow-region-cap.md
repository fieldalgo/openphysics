# Fixed

## English

- `meshine`: **a region too narrow to be filled within `max_points` is refused in the first round** instead of after the rounds that fill the cap, which took 40 s and more for a 1e-6 mm wide slab. The error names the region, its width and the least number of points. Every input that meshed gives the same mesh. [Safeguards](docs/packages/meshine/overview.md#safeguards).

## 한국어

- `meshine`: **`max_points`로 채울 수 없을 만큼 좁은 영역을 첫 반복에서 거절합니다.** 전에는 상한을 채우는 반복 뒤에 거절해, 폭 1e-6 mm 판에서 40초 넘게 걸렸습니다. 오류는 영역 이름, 폭, 가장 적은 점 수를 말합니다. 전에 메시되던 입력은 모두 같은 메시를 줍니다. [안전장치](packages/meshine/overview.md#안전장치).
