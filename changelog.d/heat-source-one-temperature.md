# Fixed

## English

- A steady heat document (`thermal.steady2d`, `thermal.steady3d`) with a `heat_source_density` whose mesh has one temperature at every node, such as a plate between two walls of the same temperature with one element through it, no longer ends in an `OverflowError`. It returns the result with `W-SOURCE-RESOLUTION`, which says that all nodes have one temperature and gives the element size that removes the warning. No solved temperature changes. See [thermal_regions2d](docs/packages/simcase/thermal_regions2d.md).

## 한국어

- `heat_source_density`가 있는 정상 열 문서(`thermal.steady2d`, `thermal.steady3d`)에서 메시의 모든 절점 온도가 같으면 `OverflowError`로 끝나던 것을 고쳤습니다. 온도가 같은 두 벽 사이의 판에 요소가 하나뿐일 때가 그렇습니다. 이제 결과를 돌려주고, `W-SOURCE-RESOLUTION`이 모든 절점의 온도가 같다는 것과 경고를 없애는 요소 크기를 말합니다. 풀린 온도는 바뀌지 않습니다. [thermal_regions2d](packages/simcase/thermal_regions2d.md)를 보십시오.
