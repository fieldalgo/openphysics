# Fixed

## English

- Studio, multiphysics model: **a value typed right after another edit could be cut short in the model.** The answer of the model check drew the settings again while the next field was being typed in, and `0.8125` was stored as `0.8` or `0`. The fields now stay in place while the settings are updated. Tab also goes on to the next field after a value was changed; the cursor was lost before.

## 한국어

- Studio 다중물리 모델: **한 칸을 고친 뒤 곧바로 친 값이 잘려 모델에 들어갈 수 있었습니다.** 다음 칸을 치는 동안 모델 확인의 답이 설정 칸을 새로 그려, `0.8125`가 `0.8`이나 `0`으로 저장됐습니다. 이제 설정을 고쳐 그리는 동안 칸이 그대로 남습니다. 값을 바꾼 뒤 Tab을 누르면 다음 칸으로 갑니다. 전에는 커서가 사라졌습니다.
