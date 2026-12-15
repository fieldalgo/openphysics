# Changed

## English

- `simcase`: **the views of one multiphysics document share the region complex of their geometry block.** Each physics entry of a multiphysics document is read and validated as its own view of the same version 1 geometry block, and a view that evaluated the block's region complex kept it to itself, so every view whose kind reads the complex evaluated the block again. The views now share one evaluation per geometry block; a different block, a document outside a multiphysics envelope and a region hand-off whose model is not its document's keep their own, as before. Results are unchanged.

## 한국어

- `simcase`: **다중물리 문서의 뷰들이 형상 블록의 영역 복합체를 함께 씁니다.** 다중물리 문서의 물리 항목은 같은 버전 1 형상 블록의 뷰로 하나씩 읽고 검증하는데, 블록의 영역 복합체를 평가한 뷰가 그것을 혼자 가지고 있어 복합체를 읽는 종류의 뷰마다 블록을 다시 평가했습니다. 이제 뷰들은 형상 블록마다 평가 하나를 함께 씁니다. 다른 블록, 다중물리 봉투 밖의 문서, 모델이 자기 문서의 것이 아닌 영역 인계는 전처럼 각자 가집니다. 결과는 바뀌지 않습니다.
