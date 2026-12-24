# Changed

## English

- `galerkin`: **explicit dynamics refuses two contact tags of one body for what it is.** A `SurfacePair3D` between two face tags of one connected body (the inner faces of a U whose arms close, say) passed the declaration check and was then refused at the start as a deep overlap of every node, which named node numbers and no cause. It is now refused when declared: both tags lie on one connected body, and contact of a body with itself is not supported. Without a pair such a body passes through itself without force or warning (a U of 5 mm cells whose arms close at 3 m/s each: 5.5 mm through). [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#use-and-refusals).

## 한국어

- `galerkin`: **양해법 동역학이 한 물체의 두 접촉 태그를 그 까닭대로 거부합니다.** 이어진 한 물체의 두 면 태그(예: 팔이 닫히는 U의 안쪽 면) 사이의 `SurfacePair3D`는 선언 검사를 지난 뒤 시작에서 모든 절점의 깊은 겹침으로 거부되었고, 그 문구는 절점 번호만 말하고 까닭을 말하지 않았습니다. 이제 선언할 때 거부합니다: 두 태그가 이어진 한 물체에 있으며, 물체 자신과의 접촉은 지원하지 않습니다. 짝이 없으면 그런 물체는 힘도 경고도 없이 자기 자신을 지나갑니다(5 mm 셀의 U에서 팔이 각각 3 m/s로 닫힐 때 5.5 mm 지나감). [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#사용과-거부).
