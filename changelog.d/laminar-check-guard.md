# Fixed

## English

- `simcase`: **the laminar check after a flow solve no longer costs the flow.** In `flow.navier_stokes2d`, `thermal.conjugate2d` and the 2D fluid–structure documents an error inside the check for a straight duct (a MemoryError, say) made the whole run fail after the flow was solved; in the 3D, transient and 3D conjugate kinds it was kept to the log. Every kind now returns the solved fields unchanged and raises `W-CHECK-FAILED` at the physics entry in place of the Reynolds number. A document written wrongly is still refused before the solve. [Flow documents](docs/packages/simcase/flow2d.md#reynolds-number-of-a-pipe-or-channel).

## 한국어

- `simcase`: **흐름을 푼 뒤의 층류 검사가 이제 흐름을 잃게 하지 않습니다.** `flow.navier_stokes2d`, `thermal.conjugate2d`, 2D 유체–구조 문서에서는 곧은 덕트 검사 안의 오류(예: MemoryError)가 흐름을 다 푼 뒤 실행 전체를 실패하게 했고, 3D, 과도, 3D 공액 종류에서는 로그에만 남았습니다. 이제 모든 종류가 푼 장을 그대로 돌려주고, Reynolds 수 대신 물리 항목에 `W-CHECK-FAILED`를 냅니다. 잘못 적은 문서는 여전히 풀이 전에 거부합니다. [유동 문서](packages/simcase/flow2d.md#관과-채널의-레이놀즈-수).
