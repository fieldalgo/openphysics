# Fixed

## English

- Studio: **a value typed right after another edit could be lost or stored cut short.** The server's answer to the first edit drew the settings again while the next field was being typed in: on the multiphysics page `0.8125` was stored as `0.8` or `0`, and on the 3D model, 3D frames, 2D physics, Plates and shells and Transient magnetics pages the text was lost when the answer came late. The field in use on these six pages now stays, also with an input method such as Korean and when a run is done meanwhile. The optical, heat and Joule heating pages are not changed: a run done or failed while you type there can still cut the value short. **Values entered before this fix can be wrong.** On the multiphysics page the field shows the stored number, so open such a model and compare its values with your notes: a wrong one is the start of the number typed, or `0`, and the message said *Value updated*. On the other pages the field went back to the value before. The page of a slow or busy computer, or a large model, was affected most.
- Studio, 3D frames, Plates and shells, 2D physics and Transient magnetics: **File › Save (Ctrl+S), Export and Run took the value before when a typed one was not applied yet**, and Save said *Saved*. They now stop, name the field and ask for Apply first. The typed text also stays when another field of the page is applied.
- Studio, multiphysics and 3D models: Tab goes on to the next field after a value was changed; the cursor was lost before.

## 한국어

- Studio: **한 칸을 고친 뒤 곧바로 친 값이 사라지거나 잘려 저장될 수 있었습니다.** 다음 칸을 치는 동안 앞 편집에 대한 서버의 답이 설정 칸을 새로 그렸기 때문입니다. 다중물리 화면에서는 `0.8125`가 `0.8`이나 `0`으로 저장됐고, 3D 모델, 3D 골조, 2D 물리, 판·쉘, 과도 자기 화면에서는 답이 늦게 오면 치던 글이 사라졌습니다. 이제 이 여섯 화면에서 쓰고 있는 칸은 그대로 남습니다. 한글 입력기로 칠 때도, 그 사이 실행이 끝날 때도 같습니다. 광학, 열, 줄 발열 화면은 고치지 않았습니다. 그 화면에서는 치는 동안 실행이 끝나거나 실패하면 값이 아직 잘릴 수 있습니다. **이 고침 전에 넣은 값은 틀렸을 수 있습니다.** 다중물리 화면의 칸은 저장된 수를 보여 주므로, 그런 모델을 열어 적어 둔 값과 견주어 보십시오. 틀린 값은 친 수의 앞부분이거나 `0`이고, 그때 화면은 *Value updated*라고 했습니다. 다른 화면에서는 칸이 전의 값으로 돌아갔습니다. 컴퓨터가 느리거나 바쁠 때, 모델이 클 때 더 잘 일어났습니다.
- Studio 3D 골조, 판·쉘, 2D 물리, 과도 자기: **친 값을 아직 적용하지 않았을 때 파일 › 저장(Ctrl+S), 내보내기, 실행이 전의 값을 쓰고**, 저장은 *Saved*라고 했습니다. 이제 멈추고 그 칸의 이름을 말하며 Apply를 먼저 누르라고 합니다. 같은 화면의 다른 칸을 적용해도 친 글은 남습니다.
- Studio 다중물리와 3D 모델: 값을 바꾼 뒤 Tab을 누르면 다음 칸으로 갑니다. 전에는 커서가 사라졌습니다.
