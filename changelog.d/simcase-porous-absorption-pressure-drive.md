# Changed

## English

- `simcase`: at an absorption boundary driven by `prescribed_acoustic_pressure`, the plane-wave check of the `sound_absorption_coefficient` now reads the normal velocity into the gas. The pressure there is uniform by definition, so the check could not fire before: with foam over half of a 2D layer the coefficient read 0.502 with no warning, where the velocity-driven document gives none. With `"wall_model": "resolved"` such a boundary is not checked (the velocity has the walls' no-slip profile), and a warning says so.

## 한국어

- `simcase`: `prescribed_acoustic_pressure`로 구동한 흡음 경계에서 `sound_absorption_coefficient`의 평면파 검사는 이제 기체로 들어가는 법선 속도를 봅니다. 거기서는 압력이 정의상 고르므로 전에는 검사가 울릴 수 없었습니다. 2D 층의 절반만 폼을 덮으면 경고 없이 0.502가 나왔고, 속도로 구동한 같은 문서는 값을 주지 않습니다. `"wall_model": "resolved"`에서는 그런 경계를 검사하지 않으며(속도가 벽의 미끄럼 없는 분포를 가짐), 그렇다고 경고합니다.
