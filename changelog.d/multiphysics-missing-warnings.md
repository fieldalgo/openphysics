# Fixed

## English

- A [multiphysics document](docs/packages/simcase/multiphysics_document.md) now gives three findings that only a document of one physics gave. A temperature that looks like a Celsius value written in K (`W-CELSIUS-AS-KELVIN`) is found by comparing the temperatures of all its entries: a stress-free temperature of `27 K` beside walls at 300 K said nothing before. Walls that truly are at 77 K beside room-temperature assembly warn too; an `accept` beside the value acknowledges it. Solids above 4000 K leave the note `I-VERY-HOT` at the heat entry, with the key of the current that heats them. And the steady 3D heat of a current is checked against quadratic elements (`W-HEAT-RESOLUTION`), as written heat is: a small chip on a board could be 10 to 28 % too cool with no warning. No answer changes. The last check costs one more heat solve; `check_resolution: false` in the heat entry turns it off. A chain with radiation at a solid's face, or on more than 90,000 tetrahedra, now says that this check was not made.

## 한국어

- [다중물리 문서](packages/simcase/multiphysics_document.md)가 이제 단일 물리 문서만 알리던 세 가지를 알립니다. 섭씨 값을 K로 적은 듯한 온도(`W-CELSIUS-AS-KELVIN`)를 모든 항목의 온도를 견주어 찾습니다. 전에는 300 K인 벽 옆의 무응력 온도 `27 K`에 아무 말도 없었습니다. 실온에서 조립한 부품의 정말 77 K인 벽에도 알리며, 값 옆의 `accept`로 확인합니다. 고체가 4000 K를 넘으면 열 항목에 `I-VERY-HOT`을 남기고, 데우는 전류의 키를 함께 적습니다. 전류의 정상 3D 열도 적어 준 열처럼 2차 요소와 견줍니다(`W-HEAT-RESOLUTION`). 판 위의 작은 칩은 경고 없이 10~28 % 덜 뜨겁게 나올 수 있었습니다. 답은 바뀌지 않습니다. 마지막 검사에는 열 풀이가 한 번 더 들며, 열 항목의 `check_resolution: false`로 끕니다. 고체 면에 복사가 있거나 사면체가 90,000개를 넘는 사슬은 이제 이 검사를 하지 않았다고 알립니다.
