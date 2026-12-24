# Fixed

## English

- Studio: **Run no longer drops a value typed and not applied.** On 2D physics, Plates and shells, Transient magnetics and 3D frames, a value typed into a form without pressing its Apply was ignored by Run, and the page then said "Run 1 matches the model". Run now applies such values first and says so, or stops with the refusal when one is not valid, leaving the text in its field. The 3D model's times and source window stop the run with their names instead. Typed text also survives a redraw of the page. On 2D physics and 3D frames, opening another example, problem type, document or session over an edited model or one with runs asks first, and the map of the model left no longer raises an error. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- Studio: **Run이 적고 적용하지 않은 값을 버리지 않습니다.** 2D physics, Plates and shells, Transient magnetics, 3D frames에서 양식에 적고 Apply를 누르지 않은 값을 Run이 무시하고, 화면은 "Run 1 matches the model"이라고 했습니다. 이제 Run이 그런 값을 먼저 적용하고 그렇게 말하며, 값이 틀리면 거부와 함께 멈추고 글은 필드에 남습니다. 3D 모델의 시간과 소스 창은 대신 그 이름과 함께 실행을 멈춥니다. 적은 글은 화면을 다시 그려도 남습니다. 2D physics와 3D frames에서 고쳤거나 실행이 있는 모델 위에 다른 예제, 문제 유형, 문서, 세션을 열면 먼저 묻고, 떠난 모델의 지도가 더는 오류를 내지 않습니다. [작업 공간](packages/simcase/workspace.md).
