# Fixed

## English

- **Studio, 3D model: Save says when text is typed but not applied.** Save, Save As and Export wrote the old value without a word while the study times or the source time window held text whose button was not pressed. Now they stop and name the field, as Run does. So do the body force, the initial velocity and displacement, the material axes, and the temperatures and stored times of a moisture model. The text stays when another row or another model is opened, and its row is marked (✎); a file or a reload that would take it away asks first ([Text typed and not applied](docs/packages/simcase/workspace.md)).
- **Studio: *Save project, then open* no longer opens the other file when nothing was saved.** It did when Save was refused or its file dialog was cancelled, and the edits were lost.

## 한국어

- **Studio, 3D 모델: 적고 적용하지 않은 글이 있으면 Save가 말합니다.** 해석 시각이나 원천의 시간 창에 글을 적고 단추를 누르지 않으면 Save, Save As, Export가 말없이 옛 값을 썼습니다. 이제 Run처럼 멈추고 그 칸의 이름을 말합니다. 체적력, 초기 속도와 초기 변위, 재료 축, 습기 모델의 온도와 저장 시각도 그렇습니다. 다른 행이나 다른 모델을 열어도 글이 남고 그 행에 표시(✎)가 붙습니다. 파일을 열거나 새로 고쳐 글이 사라질 때는 먼저 묻습니다([적고 적용하지 않은 글](packages/simcase/workspace.md)).
- **Studio: *Save project, then open*은 저장하지 못했으면 다른 파일을 열지 않습니다.** 전에는 저장이 거부되거나 파일 창을 취소해도 열어서 고친 내용이 사라졌습니다.
