# Fixed

## English

- Studio, 3D frames: a value written with an accepted warning, `{"value": "50 mm", "accept": {…}}`, was shown as that JSON text in its field. It is now shown and edited as the value alone, and the reason stays with the value, as on the other pages; a switch of units keeps it too.
- Studio, 3D models: after a save that failed or was cancelled, the message that says why was replaced within a second when *Save the project to keep the result maps: browser recovery keeps only the runs' values.* came at that moment. That note now waits until the message has stood for 5 seconds and no question is open, and is then added to it.
- Studio, 2D physics: the pages of porous media, semiconductors and conjugate heat transfer refused units that a document may use, such as `min`, `mK`, `degC` or `W/(cm K)`, so a value of a file in such a unit could not be edited or applied. They now take every unit the document reader takes, as the other pages do.
- Studio, 2D physics: a transient flow document whose `initial_velocity` was written `{"unit", "values"}` did not open (*join is not a function*). It opens, and its times may be given by start, stop and steps.

## 한국어

- Studio 3D 골조: 경고를 받아들인 값 `{"value": "50 mm", "accept": {…}}`이 칸에 JSON 글 그대로 나왔습니다. 이제 다른 화면처럼 값만 보여 주고 값만 고치며, 이유는 값과 함께 남습니다. 단위를 바꿔도 남습니다.
- Studio 3D 모델: 저장이 실패하거나 취소된 까닭을 알리는 글이, *Save the project to keep the result maps: browser recovery keeps only the runs' values.* 안내가 그때 나오면 1초 안에 사라졌습니다. 이제 이 안내는 앞 글이 5초 동안 보이고 열린 질문이 없을 때까지 기다렸다가 그 글에 덧붙습니다.
- Studio 2D 물리: 다공성 매질, 반도체, 복합 열전달 화면이 `min`, `mK`, `degC`, `W/(cm K)`처럼 문서가 받는 단위를 거절해서, 그런 단위로 적은 파일의 값을 고치거나 적용할 수 없었습니다. 이제 다른 화면처럼 문서가 받는 단위를 모두 받습니다.
- Studio 2D 물리: `initial_velocity`를 `{"unit", "values"}`로 적은 과도 유동 문서가 열리지 않았습니다(*join is not a function*). 이제 열리며, 시각을 시작, 끝, 단계 수로 적어도 됩니다.
