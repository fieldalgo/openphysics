# Changed

## English

- The CAD document version 16 draft refuses a file whose faces share edges three or more times and give no solid with `CAD_IMPORT` `nonmanifold` (`edges_over_two`, `faces`) in place of `empty`, so Studio can say that an extra face shares the solid's edges; the worker does not guess which faces to leave out.

## 한국어

- CAD 문서 16판 초안은 면이 모서리를 세 번 이상 함께 써서 솔리드가 나오지 않는 파일을 `empty` 대신 `CAD_IMPORT` `nonmanifold`(`edges_over_two`, `faces`)로 거부하여, Studio가 남는 면이 솔리드의 모서리를 함께 쓴다고 말할 수 있게 합니다. 작업기는 어떤 면을 뺄지 짐작하지 않습니다.
