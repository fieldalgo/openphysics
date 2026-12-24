# Changed

## English

- `simcase run --strict` exits 3, with the results written, when an acoustic run raises a warning after the document's check: a sound field that is not a plane wave at an absorption boundary, a coarse mesh in an absorber, a perforated plate outside its model or too loud, an octave band that is not resolved. `accept` on the object the warning names acknowledges it.

## 한국어

- 음향 해석이 문서 검사 뒤에 경고를 내면 `simcase run --strict`는 결과를 쓴 채 3으로 끝납니다. 흡음 경계의 음장이 평면파가 아닐 때, 흡음재 안의 메시가 성길 때, 타공판이 모델 범위를 벗어나거나 소리가 너무 클 때, 옥타브 밴드가 분해되지 않았을 때입니다. 경고가 가리키는 항목에 `accept`를 적으면 확인한 것으로 봅니다.
