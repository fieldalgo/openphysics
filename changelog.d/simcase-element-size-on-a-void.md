# Fixed

## English

- `simcase`: **a `mesh.controls` entry that gives an `element_size` to a void of a 2D geometry is refused.** A void is not meshed, so the size did nothing. The refusal names the void and what to use: a `mesh.controls` entry with `near`, `far` and `refinement_distance` refines the mesh around it. [Mesh controls](docs/packages/simcase/geometry_engine.md#meshcontrols).

## 한국어

- `simcase`: **2D 형상의 빈 곳에 `element_size`를 준 `mesh.controls` 항목을 거부합니다.** 빈 곳은 메시하지 않으므로 그 크기는 아무 일도 하지 않았습니다. 거부 문장이 빈 곳의 이름과 대신 쓸 것을 알려 줍니다. `near`, `far`, `refinement_distance`를 준 `mesh.controls` 항목이 그 둘레의 메시를 촘촘히 합니다. [메시 제어](packages/simcase/geometry_engine.md#meshcontrols).
