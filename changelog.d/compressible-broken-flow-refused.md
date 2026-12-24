# Changed

## English

- `galerkin`, `simcase`: **a 2D compressible inviscid run whose flow has broken up is refused instead of returned** (`CompressibleFlowCollapseError`; `E-SOLVE-STOPPED` in a document). A subsonic channel whose wake reached the `subsonic_outflow` came back at Mach 115 without an error. Each returned state is now judged by the entropy and the total enthalpy that the initial state and the inflows allow; the message says what broke, when, where, and which outflow to move or change. Runs that pass give the same results as before. [Page](docs/packages/simcase/compressible_flow2d.md).

## 한국어

- `galerkin`, `simcase`: **2D 압축성 비점성 실행의 유동이 무너졌으면 돌려주지 않고 거부합니다**(`CompressibleFlowCollapseError`, 문서에서는 `E-SOLVE-STOPPED`). 후류가 `subsonic_outflow`에 닿은 아음속 유로가 오류 없이 마하 115의 답을 돌려준 일이 있습니다. 이제 돌려줄 상태마다 초기 상태와 유입이 허용하는 엔트로피와 전엔탈피로 판정합니다. 메시지는 무엇이, 언제, 어디서 무너졌고 어느 출구를 옮기거나 바꿀지 말합니다. 통과한 실행의 결과는 전과 같습니다. [문서](packages/simcase/compressible_flow2d.md).
