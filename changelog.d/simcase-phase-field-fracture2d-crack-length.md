# Fixed

## English

- `simcase`: an initial crack in a `mechanics.phase_field_fracture2d` document is now held as long as written. The
  hold reached one hold radius past an end inside the body, so the crack was that much longer, and on a uniform
  0.045 mm mesh the shipped example's reaction was 7 % low. Each inner end is moved in by the radius, and a crack
  not longer than it is refused. The example's numbers move by 1 to 2 %; the page lists each old and new value.
  [Phase-field fracture documents](docs/packages/simcase/mechanics_phase_field_fracture2d.md).

## 한국어

- `simcase`: `mechanics.phase_field_fracture2d` 문서의 초기 균열을 이제 적힌 길이대로 묶습니다. 묶음이 몸체 안의 끝을 묶음 반지름
  하나만큼 넘어 균열이 그만큼 길었고, 고른 0.045 mm 메시에서 출하 예제의 반력이 7 % 낮았습니다. 안쪽 끝마다 반지름만큼 안으로
  옮기고, 그보다 길지 않은 균열은 거부합니다. 예제의 수치는 1–2 % 바뀌며, 페이지가 옛 값과 새 값을 모두 적습니다.
  [상장 파괴 문서](packages/simcase/mechanics_phase_field_fracture2d.md).
