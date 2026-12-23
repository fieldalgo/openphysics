# Fixed

## English

- `simcase`: **one name on two opposite faces drives both along their own normals.** In an `acoustics.thermoviscous2d` document with `"wall_model": "resolved"`, `outward_normal_velocity` on a selection or `boundary_tags` name that held two parallel faces used the normal of the first edge for both, so one face moved the wrong way: two faces of a square pushing inward gave zero pressure, silently. Recompute such documents. A name whose faces are not parallel is still refused.
- `simcase`: an `acoustics.thermoviscous2d` document reports, as `W-BOUNDARY-LAYER-MESH`, a boundary whose delivered mean velocity or end impedance is more than 1 % from the one given.

## 한국어

- `simcase`: **마주 보는 두 면을 가리키는 한 이름이 두 면을 각자의 법선 방향으로 구동합니다.** `"wall_model": "resolved"`인 `acoustics.thermoviscous2d` 문서에서 평행한 두 면을 담은 선택이나 `boundary_tags` 이름에 `outward_normal_velocity`를 주면 첫 변의 법선을 두 면 모두에 썼기 때문에 한 면이 반대로 움직였습니다. 정사각형의 두 면이 안쪽으로 밀어도 압력이 0이 되었고 알림도 없었습니다. 그런 문서는 다시 계산하세요. 면들이 평행하지 않은 이름은 지금처럼 거절합니다.
- `simcase`: `acoustics.thermoviscous2d` 문서가 전달된 평균 속도나 끝 임피던스가 입력과 1 % 넘게 다른 경계를 `W-BOUNDARY-LAYER-MESH`로 알립니다.
