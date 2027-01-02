# Added

## English

- A `mechanics.thermoelastic3d` run now says when its temperature is off: at `element_order` 1 its steady heat solve gets the checks of `thermal.steady3d` (`W-SOURCE-RESOLUTION`, `W-CONVECTION-CORNER` and `W-HEAT-RESOLUTION` with each region's highest and lowest temperature), with the same limits, and the new `check_resolution` key. Result arrays are unchanged, bit for bit; the displacement and stress come from that temperature. Judged on 200 random documents: of 73 runs more than 5 % off in temperature, 72 now warn; none of 45 runs within 2 % gets `W-HEAT-RESOLUTION`. Above 90,000 tetrahedra the second solve is not made, and the run carries `W-CHECK-FAILED` however fine its mesh is; `check_resolution: false` replaces it with one `I-HEAT-RESOLUTION-SKIPPED` line.

## 한국어

- `mechanics.thermoelastic3d` 실행은 이제 온도가 틀리면 말합니다. `element_order` 1에서 정상 열 풀이가 `thermal.steady3d`의 검사(`W-SOURCE-RESOLUTION`, `W-CONVECTION-CORNER`, 영역마다 가장 높고 낮은 온도를 보는 `W-HEAT-RESOLUTION`)를 같은 한계로 받고, 새 키 `check_resolution`이 생겼습니다. 결과 배열은 비트까지 그대로이며, 변위와 응력은 이 온도에서 나옵니다. 무작위 문서 200건에서 온도가 5 % 넘게 틀린 73건 중 72건이 이제 경고하고, 2 % 안인 45건 중 `W-HEAT-RESOLUTION`을 받은 것은 없습니다. 사면체가 90,000개를 넘으면 두 번째 풀이를 하지 않고, 메시가 아무리 고와도 `W-CHECK-FAILED`가 붙습니다. `check_resolution: false`로 쓰면 그 대신 `I-HEAT-RESOLUTION-SKIPPED` 한 줄이 나옵니다.
