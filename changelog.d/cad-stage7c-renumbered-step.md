# Fixed

## English

- `simcase`: **Replacing a STEP file in a CAD document refuses a file whose solids are numbered differently.** Each import's solid is compared with the new file's by product names, face count, volume and centroid; a missing or different solid is refused with `CAD_IMPORT` `item` or the new reason `renumbered`, naming the candidates, and the same solid at a changed size is accepted.

## 한국어

- `simcase`: **CAD 문서에서 STEP 파일을 바꿀 때 솔리드 번호가 다른 파일을 거부합니다.** 가져오기마다 솔리드를 제품 이름, 면 수, 부피, 중심으로 새 파일의 것과 비교하며, 없거나 다른 솔리드는 후보를 밝혀 `CAD_IMPORT` `item`이나 새 이유 `renumbered`로 거부하고, 크기만 바뀐 같은 솔리드는 받습니다.
