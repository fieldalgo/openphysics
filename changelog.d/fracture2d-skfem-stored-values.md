# Added

## English

- Tests: **stored scikit-fem values for the 2D crack-tip integrals.** A record in `tests/galerkin/reference_values/scikit-fem/` holds J, K_I and K_II for a crack in a disc under the Williams mode I and mixed-mode boundary displacement (plane strain) and for a centre-cracked plate in tension (plane stress), on the registered meshine slit meshes, from an independent scikit-fem 12.0.2 P1 solve with its own equivalent domain and interaction integrals. It is a same-discretization, report-only comparison. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **2D 균열 끝 적분의 scikit-fem 저장값.** `tests/galerkin/reference_values/scikit-fem/`의 레코드에 Williams 모드 I·혼합 모드 경계 변위를 받는 원판 균열(평면 변형률)과 인장을 받는 중앙 균열 판(평면 응력)의 J, K_I, K_II를, 등록한 meshine 슬릿 메시에서 독립 scikit-fem 12.0.2 P1 풀이와 자체 등가 영역·상호 적분으로 계산한 값을 담았습니다. 같은 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
