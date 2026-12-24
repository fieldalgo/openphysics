# Added

## English

- `simcase`: **a document is told when it uses a library material where its values do not hold.** Steady heat compares a constant's own temperature with the solved temperatures of the regions that use it: `I-LIBRARY-TEMPERATURE` from 1 K away, `W-LIBRARY-TEMPERATURE` from 100 K or outside the range of the substance's own tables. Buoyant flow gives the same warning by its reference temperature. `W-LIBRARY-DIRECTION` marks a value that holds along one direction, such as the ordinary-ray index of `LiNbO3` or the through-thickness conductivity of FR-4. Results do not change. Both warnings are accepted under `physics.<name>.accept`, which these kinds now take; **a document that passed `--strict` before can now end with exit code 3.** [Guide](docs/modeling/materials.md#put-a-library-material-into-a-document).

## 한국어

- `simcase`: **라이브러리 재료의 값이 성립하지 않는 곳에 쓰이면 알려 줍니다.** 정상 열은 상수의 온도를 그 재료를 쓰는 영역의 풀린 온도와 비교합니다. 1 K 넘게 다르면 `I-LIBRARY-TEMPERATURE`, 100 K 이상이거나 그 물질의 표 범위 밖이면 `W-LIBRARY-TEMPERATURE`입니다. 부력 유동은 기준 온도로 같은 경고를 냅니다. `W-LIBRARY-DIRECTION`은 `LiNbO3`의 정상광 굴절률이나 FR-4의 두께 방향 열전도율처럼 한 방향에서만 성립하는 값에 붙습니다. 결과는 바뀌지 않습니다. 두 경고는 이 종류들이 새로 받는 `physics.<name>.accept`에서 인정합니다. **전에 `--strict`를 통과하던 문서가 이제 종료 코드 3으로 끝날 수 있습니다.** [안내](modeling/materials.md#라이브러리-재료를-문서에-넣기).
