# Added

## English

- `simcase`: **`mechanics.rotating_modes3d` documents.** The Campbell diagram of one supported `3d` component that spins at 1 to 100 speeds (frequencies, growth rates, whirl), its critical speeds, and its mode shapes at one speed run without Python by `simcase run`. Frequencies are in the frame that turns with the body; for a declared `axisymmetric_rotor` the summary adds the stationary frame's frequency and direction. `static_deformation: "large"` vibrates about the shape that the spin bends the body into, and `W-LARGE-STATIC-DEFORMATION` (new) names the speed from which it is needed. `prestress_supports` that let go of a face, or on which the static state has already buckled, are warned about. The arrays equal `galerkin.rotating_modes3d` bit for bit. Examples `rotating_overhung_rotor` and `rotating_blade_oblique`. [Spinning components](docs/packages/simcase/mechanics_rotating_modes3d.md).

## 한국어

- `simcase`: **`mechanics.rotating_modes3d` 문서.** 회전수 1–100개로 도는 지지된 `3d` 구성 요소 하나의 캠벨 선도(진동수, 증가율, 선회), 임계 회전수, 한 회전수에서의 모드 형상을 `simcase run`으로 Python 없이 구합니다. 진동수는 물체와 함께 도는 좌표계의 값이며, `axisymmetric_rotor`를 밝힌 문서의 요약에는 정지 좌표계의 진동수와 방향도 나옵니다. `static_deformation: "large"`는 도는 힘에 휜 형상 둘레의 진동을 풀고, 새 경고 `W-LARGE-STATIC-DEFORMATION`이 언제부터 그것이 필요한지 알립니다. `prestress_supports`가 잡은 면을 진동에서 놓아주거나, 그 지지에서 정적 상태가 이미 좌굴했으면 경고합니다. 배열은 `galerkin.rotating_modes3d`와 비트까지 같습니다. 예제는 `rotating_overhung_rotor`와 `rotating_blade_oblique`입니다. [도는 구성 요소의 진동](packages/simcase/mechanics_rotating_modes3d.md).
