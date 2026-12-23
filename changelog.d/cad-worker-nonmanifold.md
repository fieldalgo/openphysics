# Changed

## English

- CAD worker: **a STEP or IGES file from which the reader makes no solid, while its faces have edges each used by three or more faces, is refused with `CAD_IMPORT` `nonmanifold`** in place of `empty` (contract version 16 sections 4.4 and 9). `params` gives `edges_over_two`, the number of such edges, and `faces`, the faces that use them by the format's numbers: STEP face entity numbers, IGES 144 or 143 directory entry numbers, at most 20, increasing. A solid and a face beside it that shares its edges (a fill or construction surface, as IGES trimmed surfaces in one face set) came in as one face set and the listing said only that the file had no solid. The worker does not guess which face to leave out. An IGES face is matched to its trimmed surface by its vertices against the surfaces' boundary end points (within 0.11 mm, the reader joining boundary pieces across gaps up to 0.1 mm). A file with no solid and no such edge is still `empty`.

## 한국어

- CAD 작업기: **읽기가 솔리드를 만들지 못했고 면들에 세 면 이상이 쓰는 변이 있는 STEP·IGES 파일은 `empty` 대신 `CAD_IMPORT` `nonmanifold`로 거부합니다**(계약 버전 16 4.4절, 9절). `params`의 `edges_over_two`는 그런 변의 수이고, `faces`는 그 변을 쓰는 면을 형식의 번호로 줍니다. STEP은 면 엔티티 번호, IGES는 144·143 디렉터리 항목 번호이며, 많아야 20개를 오름차순으로 줍니다. 솔리드와 그 변을 공유하는 옆면(채움면이나 작도면, IGES에서는 한 면 집합의 다듬은 곡면)이 한 면 집합으로 읽혀, 목록은 파일에 솔리드가 없다고만 했습니다. 작업기는 뺄 면을 짐작하지 않습니다. IGES 면은 꼭짓점을 곡면 경계 조각의 끝점과 맞춰(0.11 mm 안, 읽기가 0.1 mm까지의 경계 틈을 잇기 때문) 그 다듬은 곡면을 찾습니다. 솔리드가 없고 그런 변도 없는 파일은 여전히 `empty`입니다.
