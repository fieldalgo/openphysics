# Added

## English

- `simcase`: **`mechanics.prestressed_harmonic3d` documents.** The harmonic response of one supported `3d` component under static load runs without Python by `simcase run`, on four- or ten-node tetrahedra. `static_load` holds the constant tractions, pressures, body force or steady heat that give the stress, and `harmonic_load` the amplitudes that shake the body; a load written outside the two is refused with both places named. Displacement, stress and reactions are the vibration alone, and the static solution is saved with them. The arrays equal `galerkin.prestressed_harmonic3d` bit for bit. The two prestress warnings of `mechanics.prestressed_modes3d` apply. Example `prestressed_harmonic_tension_bar`. [Harmonic response under static load](docs/packages/simcase/mechanics_prestressed_harmonic3d.md).

## 한국어

- `simcase`: **`mechanics.prestressed_harmonic3d` 문서.** 정적 하중을 받는 `3d` 구성 요소 하나의 조화 응답을 `simcase run`으로 Python 없이 구합니다. 4절점이나 10절점 사면체를 씁니다. `static_load`에 응력을 주는 변하지 않는 견인력, 압력, 체적력이나 정상 열을, `harmonic_load`에 물체를 흔드는 진폭을 줍니다. 둘 밖에 적은 하중은 두 자리를 알려 주며 거부합니다. 변위, 응력, 반력은 진동만의 값이고 정적 해도 함께 저장합니다. 배열은 `galerkin.prestressed_harmonic3d`와 비트까지 같습니다. `mechanics.prestressed_modes3d`의 두 예응력 경고가 그대로 적용됩니다. 예제는 `prestressed_harmonic_tension_bar`입니다. [정적 하중을 받는 조화 응답](packages/simcase/mechanics_prestressed_harmonic3d.md).
