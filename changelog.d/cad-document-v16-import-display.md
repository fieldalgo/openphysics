# Added

## English

- `simcase`: **Studio and the CAD worker read an import's version 16 `name` and `appearance` alike.** In a version 16 document an `import` may carry a display `name` (1 to 80 characters, not only spaces) and an `appearance` `{"color": [r, g, b]}` with each component from 0 to 1; a wrong type or shape is refused with `CAD_SCHEMA` at the key or component, a component outside 0 to 1 with `CAD_RANGE`, alike in Studio and the worker, and in a version 15 file either key stays unknown. Both are display only: the replay, the mesh inputs and the record view a saved run is compared by leave them out.

## 한국어

- `simcase`: **Studio와 CAD 작업기가 가져오기의 버전 16 `name`과 `appearance`를 똑같이 읽습니다.** 버전 16 문서의 `import`는 표시용 `name`(1~80자, 공백만은 안 됨)과 `appearance` `{"color": [r, g, b]}`(각 성분 0~1)를 가질 수 있습니다. 형식이나 모양이 틀리면 그 키나 성분에서 `CAD_SCHEMA`로, 0~1을 벗어난 성분은 `CAD_RANGE`로 Studio와 작업기가 똑같이 거부하며, 버전 15 파일에서는 어느 키든 알 수 없는 키로 남습니다. 둘 다 표시용이어서 재생, 메시 입력, 저장한 실행을 비교하는 기록 보기에 들어가지 않습니다.
