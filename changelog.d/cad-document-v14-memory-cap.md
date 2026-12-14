# Changed

## English

- `simcase`: **Every CAD solve runs under a memory cap.** A watchdog in the solve child reads its resident memory and refuses the run with `CAD_RESULT_LIMIT` `memory` just below the server's memory limit, instead of letting it run out of memory; on Linux and Windows an address-space or job limit well above the limit bounds runaway allocation as a backstop. The version 12 memory model undercounts the direct solver's fill on compact bodies; its thresholds still refuse before solving, and the estimate shows a per-solver-path term as advice.

## 한국어

- `simcase`: **모든 CAD 풀이가 메모리 상한 아래에서 돕니다.** 풀이 자식 프로세스 안의 감시가 상주 메모리를 읽어, 메모리가 바닥나게 두는 대신 서버의 메모리 한도 바로 아래에서 `CAD_RESULT_LIMIT` `memory`로 실행을 거부합니다. Linux와 Windows에서는 한도보다 넉넉히 큰 주소 공간 한도나 작업 개체 한도가 뒷받침으로 폭주하는 할당을 묶습니다. 버전 12의 메모리 모형은 조밀한 바디에서 직접 풀이기의 채움을 적게 셉니다. 그 문턱은 여전히 풀기 전에 거부하고, 추정은 풀이기 경로별 항을 조언으로 보여 줍니다.
