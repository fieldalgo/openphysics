# Added

## English

- `simcase`: **a circuit board with its parts runs from the installed packages alone.** The new example `circuit_board_cooling` and [its page](docs/packages/simcase/circuit_board_tutorial.md) solve the temperatures of a board of boxes on hexahedra; the refusal for want of `meshloom` now names that way for a body of boxes. It said only that the mesher has to be built from source.
- `simcase` `thermal.steady3d` and `mechanics.thermoelastic3d`: the report and the summary give the highest temperature of each region, `maximum_temperature_by_region`.
- `physmat`: `corner_stress`, the array that runs on hexahedra save, is a registered name.
- `meshine`: `generate` warns when a region of the domain gets no triangle because one that was added before covers it. Such a region vanished without a word.

## 한국어

- `simcase`: **부품이 얹힌 회로 기판을 설치한 패키지만으로 풉니다.** 새 예제 `circuit_board_cooling`과 [그 문서](packages/simcase/circuit_board_tutorial.md)가 상자로 된 기판의 온도를 육면체 위에서 풉니다. `meshloom`이 없다는 거부는 이제 상자로 된 물체에 이 길을 알려 줍니다. 전에는 메셔를 소스에서 빌드하라고만 했습니다.
- `simcase` `thermal.steady3d`와 `mechanics.thermoelastic3d`: 영역마다의 가장 높은 온도 `maximum_temperature_by_region`을 실행 글과 요약에 냅니다.
- `physmat`: 육면체 실행이 저장하는 배열 `corner_stress`를 등록부의 이름으로 올렸습니다.
- `meshine`: 먼저 더한 영역에 덮여 삼각형이 하나도 없는 영역이 있으면 `generate`가 경고합니다. 전에는 그런 영역이 말없이 사라졌습니다.
