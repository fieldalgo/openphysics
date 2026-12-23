# Added

## English

- Studio CAD worker: **`--defeature-survey=<body>` reports the holes, fillets and chamfers a body has, and removes nothing.** The replay's reply gains `defeature_survey`, with `body`, `complete`, `groups` (each with `faces`, `group`, `kind`, `size_mm`), `kinds` (per kind found: `count`, `smallest_mm`, `largest_mm`) and `params`. The groups are those a `defeature` finds on that body with every size its box's diagonal. The rest of the reply is byte for byte the replay without the option, with or without `--plc`. A body the document does not make, and any body of an assembly (whose bodies have qualified IDs only), is refused `CAD_ID_UNKNOWN` at `/defeature_survey`. The search is the defeature's recognition only: on the corpus' 663-face part it adds no measurable time to the replay. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- Studio CAD 작업기: **`--defeature-survey=<body>`가 몸체에 있는 구멍·필렛·모따기를 알려 주고 아무것도 지우지 않습니다.** 재생 응답에 `defeature_survey`가 붙습니다. 안에는 `body`, `complete`, `groups`(각각 `faces`, `group`, `kind`, `size_mm`), `kinds`(찾은 종류마다 `count`, `smallest_mm`, `largest_mm`), `params`가 있습니다. 그룹은 크기를 모두 몸체 상자의 대각선으로 한 `defeature`가 그 몸체에서 찾는 것들입니다. 응답의 나머지는 `--plc`가 있든 없든 옵션 없는 재생과 바이트 단위로 같습니다. 문서가 만들지 않는 몸체와 어셈블리의 몸체(한정된 ID만 가짐)는 `/defeature_survey`에서 `CAD_ID_UNKNOWN`으로 거부합니다. 탐색은 defeature의 인식뿐이어서, 말뭉치의 663면 부품에서도 재생 시간이 눈에 띄게 늘지 않습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
