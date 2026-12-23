# Added

## English

- `galerkin.thermoviscous_acoustics`: **`adiabatic_walls`, and a check of the mesh at duct ends.** No-slip walls can now pass no heat; the complex wavenumber of an adiabatic slit agrees with the closed form to 1.4e-4. `boundary_layer_end_resolution` and a `ThermoviscousResolutionWarning` report elements longer than a boundary layer where a wall meets a driven or open end: ten layers there raise the wall loss of a 20 mm slit by 2.2 %, one layer by 0.4 %. Two tags with a condition on the same edge are refused by name. [Thermoviscous acoustics](docs/packages/galerkin/thermoviscous_acoustics.md#mesh).

## 한국어

- `galerkin.thermoviscous_acoustics`: **`adiabatic_walls`와 관 끝의 메시 확인을 더했습니다.** 점착 벽이 열을 통과시키지 않게 할 수 있습니다. 단열 슬릿의 복소 파수는 닫힌 꼴과 1.4e-4 안에서 맞습니다. 벽이 구동 끝이나 열린 끝과 만나는 곳의 요소가 경계층보다 길면 `boundary_layer_end_resolution`과 `ThermoviscousResolutionWarning`으로 알립니다. 길이 20 mm 슬릿에서 그 요소가 경계층 열 개 길이이면 벽 손실이 2.2 %, 한 개 길이이면 0.4 % 커집니다. 조건이 있는 두 태그가 같은 변을 가지면 이름을 밝혀 거절합니다. [열점성 음향](packages/galerkin/thermoviscous_acoustics.md#메시).
