# Fixed

## English

- `galerkin.thermoviscous_acoustics.solve_boundary_layer_acoustics`: **two pressure boundaries that touch no longer both count the flow of their shared node.** `acoustic_volume_velocity` of a driven end cut into two names was 8 % too high with 4 elements across, 1.7 % with 20. Each now gets its own part, and the parts add up to the flow of the whole end. Fields and powers do not change; recompute impedances and transmission losses read at such boundaries. `solve_thermoviscous_acoustics` was not affected.
- `simcase`: an `acoustics.thermoviscous2d` document reports a power transmission coefficient above 1 as `W-TRANSMISSION-END`.

## 한국어

- `galerkin.thermoviscous_acoustics.solve_boundary_layer_acoustics`: **서로 닿은 두 압력 경계가 공유 절점의 흐름을 둘 다 세지 않습니다.** 구동 끝을 두 이름으로 나누면 `acoustic_volume_velocity`가 가로 요소 4개에서 8 %, 20개에서 1.7 % 컸습니다. 이제 각자의 몫만 갖고, 합은 끝 전체의 흐름과 같습니다. 장과 파워는 바뀌지 않습니다. 그런 경계에서 읽은 임피던스와 투과 손실은 다시 계산하세요. `solve_thermoviscous_acoustics`에는 이 문제가 없었습니다.
- `simcase`: `acoustics.thermoviscous2d` 문서가 1보다 큰 파워 투과 계수를 `W-TRANSMISSION-END`로 알립니다.
