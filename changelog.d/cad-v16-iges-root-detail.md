# Changed

## English

- The CAD document version 16 draft details the IGES root product: a solid in none of the file's products has `[]` for `occurrence` and `names`, as a STEP solid outside every product; an import puts the root back, and a refusal gives the occurrence as the document wrote it. The worker pairs the 186 solids with the restated ones in DE order, fixed by an assembly round-trip test.

## 한국어

- CAD 문서 16판 초안은 IGES 뿌리 제품을 자세히 적습니다: 파일의 어느 제품에도 들지 않은 솔리드는 STEP처럼 `occurrence`와 `names`가 `[]`이고, 가져오기는 뿌리를 되돌려 놓으며, 거부는 문서가 적은 occurrence를 그대로 줍니다. 작업기는 186 솔리드를 DE 순서로 다시 쓴 솔리드와 짝지으며, 조립 왕복 시험이 이를 고정합니다.
