# Fixed

## English

- `simcase`: **Studio's Save and replace waits for the 16 MiB question, and that question names the 3D runs it saves without maps.** Over 16 MiB the question now reads *Session is 18 MB; the limit is 16 MiB. Keep the maps that fit and save Run 1 without its surface map? It keeps its temperatures, heat rates and mesh counts; Recompute brings a map back.* Keep writes only the runs it named without maps, and asks again if they changed. Save and replace used to say *Not replaced: the project file was not saved.* as soon as the question opened. Now it says so only when the save ends without writing, and Keep's file replaces the model. Until then, the Replace question says *It is saved in … without the surface maps of Run 1; if you replace this model, reopening that file gives Run 1 with values only, and Recompute brings its map back.* [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio의 Save and replace가 16 MiB 질문의 답을 기다리고, 그 질문은 맵 없이 저장할 3D 실행을 밝힙니다.** 16 MiB를 넘으면 질문은 이제 *Session is 18 MB; the limit is 16 MiB. Keep the maps that fit and save Run 1 without its surface map? It keeps its temperatures, heat rates and mesh counts; Recompute brings a map back.*로 읽힙니다. Keep은 밝힌 실행만 맵 없이 쓰며, 그 실행이 바뀌었으면 다시 묻습니다. 전에는 Save and replace가 질문이 열리자마자 *Not replaced: the project file was not saved.*라고 했습니다. 이제는 저장이 아무것도 쓰지 않고 끝날 때만 그렇게 말하고, Keep의 파일은 모델을 바꿉니다. 그때까지 Replace 질문은 *It is saved in … without the surface maps of Run 1; if you replace this model, reopening that file gives Run 1 with values only, and Recompute brings its map back.*이라고 합니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
