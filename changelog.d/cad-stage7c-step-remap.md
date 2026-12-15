# Changed

## English

- `simcase`: **Replacing a STEP file in a CAD document remaps an import whose solid was renumbered.** When the new file numbers the solid differently, the import moves to the unique solid with the same product names and placement, or, among several, the one that keeps the old volume and centroid; its face references then go unresolved for the user to pick again, and a file with no unique match is refused with its candidates named.

## 한국어

- `simcase`: **CAD 문서에서 STEP 파일을 바꿀 때 솔리드 번호가 바뀐 가져오기를 다시 맞춥니다.** 새 파일이 솔리드에 번호를 달리 매기면, 가져오기는 제품 이름과 배치가 같은 유일한 솔리드로, 여럿이면 옛 부피와 중심을 지키는 것으로 옮겨 갑니다. 그 면 참조는 사용자가 다시 고르도록 풀리지 않게 되며, 유일한 짝이 없는 파일은 후보를 밝혀 거부합니다.
