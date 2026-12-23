# Fixed

## English

- `simcase`: **a `mechanics.contact2d` rigid line pressing a flat face is solved.** A flat slave's end node lies on the joint of the rigid line's end segment, where either segment is nearest, so the run was always refused ("the contact reaches the end of the rigid surface"). A rigid line now refuses only a node beyond its polyline's actual ends; a rigid cylinder still refuses contact on the first or last facet of its arc. [The end of a rigid surface](docs/packages/simcase/mechanics_contact2d.md).

## 한국어

- `simcase`: **평평한 면을 누르는 `mechanics.contact2d` 강체 직선을 풉니다.** 평평한 종속면의 끝 절점은 강체 직선 끝 선분의 이음점에 놓이고 그곳에서는 두 선분이 똑같이 가까워, 실행이 늘 거절되었습니다("the contact reaches the end of the rigid surface"). 이제 강체 직선은 꺾은선의 실제 끝을 넘은 절점만 거절합니다. 강체 원통은 여전히 호의 첫 면이나 마지막 면의 접촉을 거절합니다. [강체 면의 끝](packages/simcase/mechanics_contact2d.md).
