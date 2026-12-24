# Fixed

## English

- `galerkin`: steady 3D Joule heating with a conductivity model that does not change between two temperatures (a temperature coefficient of 0, a constant stretch of a table) takes 2 Picard iterations instead of about 30. The relaxed step crept towards a temperature that the first iteration had already found. Documents whose conductivity changes keep their results and iterations bit for bit. The criterion G-α0, "registered, not met" for its iteration count, holds now. [3D steady Joule heating](docs/packages/galerkin/steady_joule_heat3d.md).

## 한국어

- `galerkin`: 두 온도에서 값이 같은 전도율 모델(온도 계수 0, 표의 일정한 구간)을 쓴 정상 3D 줄 발열이 Picard 약 30번 대신 2번에 끝납니다. 첫 반복이 이미 찾은 온도로 완화된 걸음이 조금씩만 다가가고 있었습니다. 전도율이 바뀌는 문서의 결과와 반복은 비트까지 그대로입니다. 반복 수가 «등록, 미충족»이던 기준 G-α0이 이제 충족합니다. [3D 정상 줄 발열](packages/galerkin/steady_joule_heat3d.md).
