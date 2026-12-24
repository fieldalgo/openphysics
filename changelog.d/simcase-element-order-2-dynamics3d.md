# Added

## English

- `simcase`, `galerkin`: **`element_order: 2` for `mechanics.harmonic3d` and `mechanics.vibroacoustic3d`.** Linear tetrahedra lock in bending; both types now also solve on ten-node tetrahedra, up to 76,000 unknowns, and the shipped examples use them: the first resonance of `harmonic_plate` is 417 instead of 559 Hz, and `vibroacoustic_plate_cavity` moves 7.14e-8 instead of 5.09e-8 m at 200 Hz. `galerkin.structural_harmonic3d.solve_structural_harmonic_3d` takes a `QuadraticMesh3D`. The vibro-acoustic solve no longer holds two factorizations at a time in a sweep. Results on linear tetrahedra are unchanged to the bit. [3D harmonic response](docs/packages/simcase/mechanics_harmonic3d.md), [3D vibro-acoustics](docs/packages/simcase/mechanics_vibroacoustic3d.md).

## 한국어

- `simcase`, `galerkin`: **`mechanics.harmonic3d`와 `mechanics.vibroacoustic3d`의 `element_order: 2`.** 선형 사면체는 굽힘에서 잠깁니다. 두 형식을 이제 미지수 76,000개까지 10절점 사면체에서도 풀고, 함께 싣는 예제가 이를 씁니다: `harmonic_plate`의 첫 공진은 559 대신 417 Hz이고, `vibroacoustic_plate_cavity`는 200 Hz에서 5.09e-8 대신 7.14e-8 m 움직입니다. `galerkin.structural_harmonic3d.solve_structural_harmonic_3d`가 `QuadraticMesh3D`를 받습니다. 음향–구조 연성 풀이는 주파수를 훑을 때 인수분해 둘을 함께 들고 있지 않습니다. 선형 사면체의 결과는 비트까지 그대로입니다. [3D 조화 응답](packages/simcase/mechanics_harmonic3d.md), [3D 음향–구조 연성](packages/simcase/mechanics_vibroacoustic3d.md).
