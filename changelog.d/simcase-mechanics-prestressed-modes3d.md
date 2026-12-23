# Added

## English

- `simcase`: **`mechanics.prestressed_modes3d` documents.** The lowest natural frequencies of one supported `3d` component under the stress of tractions, pressures, a body force or a steady temperature field run without Python by `simcase run`, on four- or ten-node tetrahedra. `prestress_supports` holds the body in the static solve when that differs from the vibration's `supports`. The static displacement and stress are saved with the modes. The arrays equal `galerkin.prestressed_modes3d` bit for bit. Loads at or above the buckling load are refused. `W-PRESTRESS-UNSTABLE` reports loads that buckle the body on the static supports alone, and `W-PRESTRESS-SUPPORT-RELEASED` a static support that the vibration does not have. Example `prestressed_modes_tension_bar`. [Frequencies under static load](docs/packages/simcase/mechanics_prestressed_modes3d.md).

## 한국어

- `simcase`: **`mechanics.prestressed_modes3d` 문서.** 견인력, 압력, 체적력이나 정상 온도장의 응력이 걸린 `3d` 구성 요소 하나의 가장 낮은 고유진동수를 `simcase run`으로 Python 없이 구합니다. 4절점이나 10절점 사면체를 씁니다. 정적 풀이의 지지가 진동의 `supports`와 다르면 `prestress_supports`로 줍니다. 정적 변위와 응력도 모드와 함께 저장합니다. 배열은 `galerkin.prestressed_modes3d`와 비트까지 같습니다. 좌굴 하중 이상의 하중은 거부합니다. 정적 지지만으로는 이미 좌굴하는 하중은 `W-PRESTRESS-UNSTABLE`로, 진동에는 없는 정적 지지는 `W-PRESTRESS-SUPPORT-RELEASED`로 알립니다. 예제는 `prestressed_modes_tension_bar`입니다. [정적 하중을 받는 고유진동수](packages/simcase/mechanics_prestressed_modes3d.md).
