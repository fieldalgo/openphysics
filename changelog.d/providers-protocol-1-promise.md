# Changed

## English

- `simcase`: **the recorded protocol 1 surface of the provider entry points no longer breaks in 0.x.** What `simcase.providers.protocol_contract(1)` records, and the behaviour the contract tests hold, changes in 0.x only with a new protocol version, and simcase keeps reading protocol 1 for at least one minor release after the release that adds protocol 2. Additions that keep protocol 1 providers working may still come and are recorded. The rest of the provider protocol stays unstable in 0.x. [What protocol 1 holds fixed](docs/packages/simcase/providers.md#what-protocol-1-holds-fixed).

## 한국어

- `simcase`: **공급자 entry point의 기록된 프로토콜 1 표면은 이제 0.x 동안 깨지지 않습니다.** `simcase.providers.protocol_contract(1)`이 기록한 것과 계약 시험이 고정하는 동작은 0.x 동안 새 프로토콜 버전으로만 바뀌며, simcase는 프로토콜 2를 더한 릴리스 뒤에도 최소 한 마이너 릴리스 동안 프로토콜 1을 읽습니다. 프로토콜 1 공급자가 계속 동작하는 추가는 여전히 올 수 있고 기록에 더합니다. 공급자 프로토콜의 나머지는 0.x 동안 여전히 불안정합니다. [프로토콜 1이 고정하는 것](packages/simcase/providers.md#프로토콜-1이-고정하는-것).
