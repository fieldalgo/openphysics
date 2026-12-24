# Added

## English

- `simcase`: **a circuit board with its parts runs from the installed packages alone.** The new example `circuit_board_cooling` and [its page](docs/packages/simcase/circuit_board_tutorial.md) solve the temperatures of a board of boxes on hexahedra; the refusal for want of `meshloom` now names that way for a body of boxes. It said only that the mesher has to be built from source.
- `simcase` `thermal.steady3d` and `mechanics.thermoelastic3d`: the report and the summary give the highest temperature of each region, `maximum_temperature_by_region`.
- `physmat`: `corner_stress`, the array that runs on hexahedra save, is a registered name.
- `meshine`: `generate` warns when a region of the domain gets no triangle because one that was added before covers it. Such a region vanished without a word.
- `simcase`: 3D heat runs print the watts that each region makes. A box that reaches outside the domain of a 3D component is named with `I-SHAPE-CLIPPED`; on hexahedra one that did so in x or y stopped the run with a `KeyError`. For a box that only touches the domain from outside the note also says that a condition on that face holds the body behind it.
- `simcase`: the refusal of too many tetrahedra names the grid of hexahedra for a body of boxes.

## 한국어

- `simcase`: **부품이 얹힌 회로 기판을 설치한 패키지만으로 풉니다.** 새 예제 `circuit_board_cooling`과 [그 문서](packages/simcase/circuit_board_tutorial.md)가 상자로 된 기판의 온도를 육면체 위에서 풉니다. `meshloom`이 없다는 거부는 이제 상자로 된 물체에 이 길을 알려 줍니다. 전에는 메셔를 소스에서 빌드하라고만 했습니다.
- `simcase` `thermal.steady3d`와 `mechanics.thermoelastic3d`: 영역마다의 가장 높은 온도 `maximum_temperature_by_region`을 실행 글과 요약에 냅니다.
- `physmat`: 육면체 실행이 저장하는 배열 `corner_stress`를 등록부의 이름으로 올렸습니다.
- `meshine`: 먼저 더한 영역에 덮여 삼각형이 하나도 없는 영역이 있으면 `generate`가 경고합니다. 전에는 그런 영역이 말없이 사라졌습니다.
- `simcase`: 3D 열 실행이 영역마다 내는 와트를 찍습니다. 3D 구성 요소의 도메인 밖으로 나간 상자는 `I-SHAPE-CLIPPED`로 알립니다. 육면체에서는 x나 y로 나간 상자가 `KeyError`로 실행을 멈췄습니다. 밖에서 도메인에 닿기만 한 상자이면, 그 면에 준 조건이 뒤의 몸체에 걸린다는 것도 말합니다.
- `simcase`: 사면체가 너무 많다는 거부가 상자로 된 물체에는 육면체 격자를 알려 줍니다.
