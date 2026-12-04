# Changed

## English

- `simcase`: **a physics kind's `geometry_3d` may be a callable that the reader asks for each document.** It receives the document being read and answers whether the kind meshes that document's `3d` component itself; an error it raises reaches the caller. Every kind today gives a bool, so no document is read differently. No behaviour changes.

## 한국어

- `simcase`: **물리 종류의 `geometry_3d`가 문서마다 읽기가 묻는 호출 가능한 값일 수 있습니다.** 읽는 문서를 받아 그 종류가 문서의 `3d` 구성 요소를 직접 메시하는지 답하며, 그 안에서 난 오류는 호출한 쪽에 그대로 전해집니다. 지금 모든 종류가 bool을 주므로 다르게 읽히는 문서는 없습니다. 동작은 바뀌지 않습니다.
