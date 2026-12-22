# Added

## English

- Studio CAD worker: **the STEP and IGES listings say what a solid that is not closed is, and what is missing.** Each listed solid gains `open_kind` (`surface_model` when the file gives the faces without a solid, `open_solid` when it gives a solid whose shell does not close, read from the file's own entity) and, for an open solid, the worker's own measures of its free edges: `free_edges` (the kernel's count of edges with one face), `largest_gap_mm`, `loops` (`{"edges", "length_mm", "planar"}`) and `repairable_at_mm` (the gap at which sewing would join every free edge to its twin, or `null` when a missing face leaves edges no twin explains). A closed solid has all of them `null`, and the import's `open` refusal carries the same keys. Tests on a box with a face missing and a box whose top face lies 0.05 mm off its edges check them against the known values. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD 작업기: **STEP과 IGES 목록이 닫히지 않은 솔리드가 무엇이고 무엇이 빠졌는지 알려 줍니다.** 목록의 솔리드마다 `open_kind`(파일이 솔리드 없이 면을 주면 `surface_model`, 셸이 닫히지 않는 솔리드를 주면 `open_solid`, 파일 자신의 엔티티에서 읽음)가 생기고, 열린 솔리드에는 작업기가 자유 모서리를 직접 잰 값이 붙습니다. `free_edges`(면 하나만 쓰는 모서리 수, 커널의 셈), `largest_gap_mm`, `loops`(`{"edges", "length_mm", "planar"}`), `repairable_at_mm`(모든 자유 모서리를 짝과 이을 수 있는 틈, 빠진 면 때문에 짝이 없는 모서리가 남으면 `null`)입니다. 닫힌 솔리드는 모두 `null`이고, 가져오기의 `open` 거부도 같은 키를 싣습니다. 면 하나가 빠진 상자와 윗면이 모서리에서 0.05 mm 떨어진 상자로 알려진 값과 맞는지 시험합니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
