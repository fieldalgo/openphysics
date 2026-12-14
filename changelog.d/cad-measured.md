# Added

## English

- Studio CAD: every run record now carries **`measured`** (CAD document version 12, draft): `{elapsed_s, phases, max_rss_mb}`. `phases` holds the seconds of `mesh` (everything before the solve), `electric`, `heat` and `structure` in the order the run went through them. `max_rss_mb` is the solve child's own peak resident memory, or null on platforms other than Linux. It is not part of what a record means.

## 한국어

- Studio CAD: 모든 실행 기록에 **`measured`** `{elapsed_s, phases, max_rss_mb}`가 붙습니다(CAD 문서 버전 12 초안). `phases`는 실행이 거친 순서대로 `mesh`(풀이 전 전부), `electric`, `heat`, `structure`의 초입니다. `max_rss_mb`는 풀이 자식 프로세스 자신의 최대 상주 메모리이고, Linux가 아닌 플랫폼에서는 null입니다. 기록의 의미에는 속하지 않습니다.
