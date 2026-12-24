# Added

## English

- `simcase`: **`W-GEOMETRY-GAP` reports a very thin strip between two shapes of a 2D component, before meshing.** Two dimensions rounded apart, such as a box of 99.998 mm in a domain of 100 mm, made the mesh follow a strip that nobody drew: over half a minute without a word. The warning names the two sides, the width and about how many triangles the strip takes; strips that take under about 1,000 together are not reported. Give both sides the same coordinate, or acknowledge a strip that is meant with `accept` on the component; `--strict` stops at it otherwise. No result changes ([thin strips](docs/packages/simcase/thermal_regions2d.md#mesh-and-solve)).

## 한국어

- `simcase`: **2D 구성 요소의 두 도형 사이에 아주 가는 틈이 있으면 메시 전에 `W-GEOMETRY-GAP`으로 알립니다.** 100 mm 영역에 99.998 mm 상자처럼 두 치수를 따로 반올림하면, 메시가 아무도 그리지 않은 틈을 따라가느라 30초 넘게 말없이 걸렸습니다. 경고는 두 변과 폭과 틈에 드는 삼각형 수를 적습니다. 모두 합쳐 약 1,000개보다 적으면 말하지 않습니다. 두 변의 좌표를 같게 적거나, 뜻한 틈이면 구성 요소의 `accept`로 인정하십시오. 그러지 않으면 `--strict`가 멈춥니다. 결과는 바뀌지 않습니다([가는 틈](packages/simcase/thermal_regions2d.md#메시와-풀이)).
