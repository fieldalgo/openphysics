# Added

## English

- `simcase` Studio: **a CAD estimate whose structure may iterate or factor answers the advisory memory of each path**, `memory_iterative_mb` and `memory_factor_mb`, right after `memory_advice_mb`, which is the larger of the two (CAD document version 14 section 9, version 16 section 15.4). The path is open at order 1 when the structure has more than 10,000 free unknowns from above (its supports decide), and at order 2 while the factorization fallback fits the memory limit. Studio can then say "about X MB when the iteration is accepted, up to Y MB if it factors" instead of the worst case alone: a structure whose supports let it iterate needs far less than the factored bound. Every existing key keeps its value, and an estimate with one path has no new keys. `cad_limits.path_undecided`, `advice_paths_mb` and `advice_paths_meshes` compute them.

## 한국어

- `simcase` Studio: **구조가 반복으로도 분해로도 풀릴 수 있는 CAD 추정이 경로마다 안내 메모리를 답합니다**. `memory_advice_mb` 바로 뒤에 `memory_iterative_mb`와 `memory_factor_mb`가 오며, `memory_advice_mb`는 둘 중 큰 값입니다(CAD 문서 버전 14 9절, 버전 16 15.4절). order 1에서는 구조의 자유 미지수가 위에서 잰 값으로 10,000을 넘을 때(지지가 경로를 정함), order 2에서는 인수분해 대체가 메모리 한도에 들어가는 동안 경로가 열려 있습니다. 그래서 Studio가 최악값만 보이는 대신 "반복이 받아들여지면 약 X MB, 분해하면 최대 Y MB"라고 말할 수 있습니다. 지지 덕분에 반복으로 풀리는 구조는 분해 한도보다 훨씬 적게 씁니다. 기존 키의 값은 모두 그대로이고, 경로가 하나인 추정에는 새 키가 없습니다. 계산은 `cad_limits.path_undecided`, `advice_paths_mb`, `advice_paths_meshes`가 합니다.
