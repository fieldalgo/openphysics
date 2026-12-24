# Added

## English

- `simcase`, `galerkin`: **`element_order: 2` for the dynamic 3D structures**: `mechanics.harmonic3d`, `mechanics.vibroacoustic3d`, `mechanics.transient3d`, `mechanics.response_spectrum3d` and `mechanics.random_vibration3d`. Linear tetrahedra lock in bending; these types now also solve on ten-node tetrahedra, up to 76,000 unknowns, and the shipped examples use them. The first resonance of `harmonic_plate` is 417 instead of 559 Hz, `transient_plate` moves 33.8 instead of 18.8 µm, and `vibroacoustic_plate_cavity` 71 instead of 51 nm at 200 Hz. The galerkin solvers of these types take a `QuadraticMesh3D` (the vibro-acoustic one already did). The vibro-acoustic solve no longer holds two factorizations at a time in a sweep. Results on linear tetrahedra are unchanged to the bit. [Element order and how fine a mesh must be](docs/packages/simcase/mechanics_harmonic3d.md#element-order).

## 한국어

- `simcase`, `galerkin`: **3D 구조 동해석의 `element_order: 2`**: `mechanics.harmonic3d`, `mechanics.vibroacoustic3d`, `mechanics.transient3d`, `mechanics.response_spectrum3d`, `mechanics.random_vibration3d`. 선형 사면체는 굽힘에서 잠깁니다. 이 형식들을 이제 미지수 76,000개까지 10절점 사면체에서도 풀고, 함께 싣는 예제가 이를 씁니다. `harmonic_plate`의 첫 공진은 559 대신 417 Hz, `transient_plate`의 변위는 18.8 대신 33.8 µm, `vibroacoustic_plate_cavity`는 200 Hz에서 51 대신 71 nm입니다. 이 형식들의 galerkin 풀이가 `QuadraticMesh3D`를 받습니다(음향–구조 연성은 전부터 받음). 음향–구조 연성 풀이는 주파수를 훑을 때 인수분해 둘을 함께 들고 있지 않습니다. 선형 사면체의 결과는 비트까지 그대로입니다. [요소 차수와 필요한 메시](packages/simcase/mechanics_harmonic3d.md#요소-차수).
