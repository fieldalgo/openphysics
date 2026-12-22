# Added

## English

- Studio CAD worker: **the STEP listing says more about each solid and its warnings.** `--step-list` (and Studio's list route) now gives each solid its `color` (the file's presentation colour, as the kernel reads it), `layer`, `hidden`, `instance` (the assembly occurrence that places it), `face_colors` (the faces' own colours, by STEP face) and `measure_reliable` (`false` when the kernel's check fails the part, closed or not), and the reply gains `issues`: the reader's warnings as structured entries `{"code", "item", "part", "paths", "values", "message"}`, one per issue of the kernel's import report, with the kernel's issue kind as `code`. The `warnings` strings stay as they were until Studio reads the new entries. The reply is assembled by `step::list_reply`, which the IGES listing (`--iges-list`) now shares: it gives the same keys, its translation notes come first among the issues, and an issue names a solid, and a face colour its face, by the DE number (186, 510) the solid is listed under. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD 작업기: **STEP 목록이 솔리드와 경고를 더 자세히 알려 줍니다.** `--step-list`(와 Studio의 목록 경로)는 이제 솔리드마다 `color`(커널이 읽은 파일의 표시 색), `layer`, `hidden`, `instance`(그것을 배치하는 조립 occurrence), `face_colors`(면 자신의 색, STEP 면별), `measure_reliable`(커널 검사가 부품을 실패시키면 닫혔든 아니든 `false`)을 주고, 응답에 `issues`가 생깁니다. 읽기 경고를 커널 가져오기 보고의 문제마다 하나씩 구조화한 항목 `{"code", "item", "part", "paths", "values", "message"}`이며 `code`는 커널의 문제 종류입니다. Studio가 새 항목을 읽을 때까지 `warnings` 문자열은 그대로 둡니다. 응답은 `step::list_reply`가 만들고, IGES 목록(`--iges-list`)도 이제 이 함수를 함께 씁니다. 같은 키를 주고, 번역 메모가 issues 앞에 오며, 문제는 솔리드를, 면 색은 면을 목록에 적힌 대로 DE 번호(186, 510)로 가리킵니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
