# Changed

## English

- `simcase`: the plane-wave check of the `sound_absorption_coefficient` compares the spread on the boundary with the incident wave's amplitude |p + ρc v| / 2, not with the mean pressure. At a pressure node of a plane standing wave the mean is near zero, so the check gave null with a wrong reason ("not a plane wave", 27,200 % for 54 mm of air at c / 4L).

## 한국어

- `simcase`: `sound_absorption_coefficient`의 평면파 검사는 경계의 퍼짐을 평균 압력이 아니라 입사파 진폭 |p + ρc v| / 2에 견줍니다. 평면 정재파의 압력 마디에서는 평균이 0에 가까워, 검사가 틀린 까닭("평면파가 아님", 공기 54 mm의 c / 4L에서 27,200 %)으로 값을 주지 않았습니다.
