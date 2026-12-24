# Changed

## English

- `simcase`: **`W-LAYER-UNRESOLVED` says the currents after t* are resolved by the mesh, not that they are right.** With steps growing by a factor of 2, they stay 12 to 13 % off after t* from the time steps, so the step warning stays relevant there. The page also says that a `reference_concentration` in the wrong unit is not checked: 1000 times too small, it made the current 6.5 times too high in one measured case. [2D electrochemistry](docs/packages/simcase/electrochemistry2d.md#physics-keys).

## 한국어

- `simcase`: **`W-LAYER-UNRESOLVED`가 t* 이후의 전류는 맞다고 하지 않고, 메시로는 분해된다고 말합니다.** 단계가 2배씩 커지면 t* 이후에도 시간 단계 때문에 12–13 % 어긋나므로, 그곳에서도 단계 경고가 유효합니다. 문서에는 잘못된 단위로 준 `reference_concentration`을 검사하지 않는다는 것도 적었습니다. 1000배 작게 주면, 잰 사례 하나에서 전류가 6.5배 컸습니다. [2D 전기화학](packages/simcase/electrochemistry2d.md#물리-키).
