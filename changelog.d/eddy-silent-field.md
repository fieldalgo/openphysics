# Fixed

## English

- `galerkin`, `simcase`: **3D transient eddy currents say when the electric field of a conductor is only rounding.** Beside two coils that lead each other's current back, a post carries what the rounding of their currents leaves, and its electric field could be wrong by any factor without a word; a `ConductorPotentialWarning` now names it. The check of the net current at the conductors' nodes, also in circuits, is held to 1e-12 instead of 1e-10 of its terms, which corrects weak induced fields. Of 3,992 random problems with extreme conductivities and steps, 8 instead of 58 have a result more than 1e-6 off without a word, and none instead of 25 more than 1e-3. No document is newly refused; results that this corrects change, others keep every bit. [Formulation](docs/packages/galerkin/transient_eddy_current_3d.md#formulation).

## 한국어

- `galerkin`, `simcase`: **3D 과도 와전류가 도체의 전기장이 반올림뿐일 때 알립니다.** 서로의 전류를 되돌리는 두 코일 옆의 기둥에는 두 전류의 반올림이 남긴 전류만 흐릅니다. 그 전기장은 아무 말 없이 몇 배든 틀릴 수 있었고, 이제 `ConductorPotentialWarning`이 이름을 들어 알립니다. 도체의 절점에서 하는 알짜 전류의 검사는 회로에서도 더한 항들의 1e-10이 아니라 1e-12까지 요구하며, 약한 유도 전기장이 이것으로 바로잡힙니다. 전도율과 걸음이 극단적인 무작위 문제 3,992개 가운데 결과 하나가 말없이 1e-6 넘게 틀린 것은 58개에서 8개로, 1e-3을 넘는 것은 25개에서 0개로 줄었습니다. 새로 거부하는 문서는 없습니다. 바로잡히는 결과만 바뀌고 나머지는 비트까지 같습니다. [정식화](packages/galerkin/transient_eddy_current_3d.md#정식화).
