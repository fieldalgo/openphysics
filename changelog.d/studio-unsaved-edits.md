# Fixed

## English

- Studio, 3D frames, Plates and shells, 2D physics and Transient magnetics: **a value typed and not applied was lost without a word when another row or the Results tab was chosen**, and the next Save said *Saved*. It now stays, also over the Library, and Save and Run go back to its row and name the field.
- Studio, Plates and shells, 2D physics and Transient magnetics: **opening another document dropped changes and runs that no file held without asking.** These pages now ask, as the 3D frames page did. On all four, reloading or closing the browser's tab asks too.
- Studio, 3D frames: Save after a value that is refused, such as `abc` for a length, said only *Saved*. It still writes the document, and now says that it does not run and why.
- Studio: the message *Nothing was saved … not applied* goes once the value is applied or set back, or its row is left. A Save right after Apply no longer says that the value is not applied.
- Studio, Plates and shells: moving, adding or removing a ply stops while another ply has a value that is not applied. The value was lost.

## 한국어

- Studio 3D 골조, 판·쉘, 2D 물리, 과도 자기: **치고 적용하지 않은 값이 다른 줄이나 Results 탭을 고르면 말없이 사라졌고**, 그다음 저장은 *Saved*라고 했습니다. 이제 모델 고르기 화면에 다녀와도 남고, 저장과 실행은 그 줄로 돌아가 칸의 이름을 말합니다.
- Studio 판·쉘, 2D 물리, 과도 자기: **다른 문서를 열면 파일로 저장하지 않은 고침과 실행이 묻지 않고 없어졌습니다.** 이제 3D 골조 화면처럼 먼저 묻습니다. 네 화면 모두 브라우저 탭을 새로 고치거나 닫을 때도 묻습니다.
- Studio 3D 골조: 길이에 `abc`를 넣는 것처럼 거부되는 값을 적용한 뒤 저장하면 *Saved*라고만 했습니다. 문서는 그대로 저장하고, 이제 실행되지 않는다는 말과 까닭을 함께 말합니다.
- Studio: *저장하지 않았습니다 … 적용되지 않았습니다*라는 말은 값을 적용하거나 되돌리거나 그 줄을 떠나면 없어집니다. 적용 직후의 저장이 값이 적용되지 않았다고 말하던 것도 고쳤습니다.
- Studio 판·쉘: 적용하지 않은 값이 있는 층이 있으면 층을 옮기거나 더하거나 빼는 일이 멈춥니다. 전에는 그 값이 사라졌습니다.
