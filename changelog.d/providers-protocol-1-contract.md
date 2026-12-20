# Added

## English

- `simcase`: **the provider entry points have contract tests and a protocol version record.** `simcase.providers.SUPPORTED_PROTOCOLS` lists the protocol versions simcase reads, and `simcase.providers.protocol_contract(1)` returns, as data shipped with simcase, what protocol 1 holds fixed: the entry-point group, the provider attributes, the `PhysicsKind` fields and defaults, the manifest keys and values and the listing keys. Tests compare the live code with that record (a removal or change fails as breaking, an unrecorded addition fails too) and install test-only provider distributions with pip to check discovery, running, the command line, Studio's listing and the refusals in a fresh process. A provider of another protocol version is refused with a message that names the supported versions. The rest of the protocol stays unstable in 0.x. [What protocol 1 holds fixed](docs/packages/simcase/providers.md#what-protocol-1-holds-fixed).

## 한국어

- `simcase`: **공급자 entry point에 계약 시험과 프로토콜 버전 기록이 생겼습니다.** `simcase.providers.SUPPORTED_PROTOCOLS`는 simcase가 읽는 프로토콜 버전을 나열하고, `simcase.providers.protocol_contract(1)`은 프로토콜 1이 고정하는 것(entry point 그룹, 공급자 속성, `PhysicsKind` 필드와 기본값, manifest 키와 값, 목록 키)을 simcase와 함께 배포되는 데이터로 돌려줍니다. 시험은 실제 코드를 그 기록과 비교하고(빠지거나 바뀌면 깨지는 변경으로, 기록되지 않은 추가도 실패), 시험 전용 공급자 배포판을 pip으로 설치해 새 프로세스에서 발견·실행·명령줄·Studio 목록·거부를 확인합니다. 다른 프로토콜 버전의 공급자는 지원 버전을 밝힌 메시지로 거부됩니다. 프로토콜의 나머지는 여전히 0.x 동안 불안정합니다. [프로토콜 1이 고정하는 것](packages/simcase/providers.md#프로토콜-1이-고정하는-것).
