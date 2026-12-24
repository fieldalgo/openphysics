# Changed

## English

- `simcase`: **the moving conductor's potential estimate says when it is not computed, and when most of a loss is error.** Above 200,000 unknowns it is solved only with PyAMG, whose residual is checked; without PyAMG, or where that solve does not converge, the summary's `potential_error` says "not computed" instead of a direct solve of that size after the main one. Where the potential removes all of the loss to round-off it is "not usable". Above an estimated excess of 100 % the warning says that most of the reported loss is error. [3D moving conductors](docs/packages/simcase/em_moving_conductor3d.md).

## 한국어

- `simcase`: **이동 도체의 퍼텐셜 추정이 계산되지 않은 때와, 손실 대부분이 오차인 때를 말합니다.** 미지수 200,000개를 넘으면 PyAMG로만 풀고 그 잔차를 확인합니다. PyAMG가 없거나 그 풀이가 수렴하지 않으면, 본 풀이 뒤에 그만한 직접 풀이를 하는 대신 요약의 `potential_error`가 "not computed"라고 말합니다. 퍼텐셜이 반올림 수준까지 손실을 모두 덜어 내면 "not usable"입니다. 추정 초과가 100 %를 넘으면 경고가 보고된 손실 대부분이 오차라고 말합니다. [3D 이동 도체](packages/simcase/em_moving_conductor3d.md).
