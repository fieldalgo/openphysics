# Added

## English

- `simcase.studio`: **a CAD solve child runs under the study memory limit, and a solve that outgrows it is refused.**
  - `cad_memory` starts each solve child with its limit. A watchdog in the child reads its resident memory every 20 ms and refuses the run when it passes the limit less a margin, the smaller of 512 MB and 5 % of the limit:
    - Linux reads the resident set, macOS the physical footprint, Windows the working set.
  - The watchdog is best-effort: a single allocation inside one poll can carry a run past the limit before it is refused. A backstop the system enforces bounds the worst case, at 3 times the limit plus 64 MB:
    - Linux: an address-space limit (RLIMIT_AS), plus the address space the child has reserved but not made resident when it applies;
    - Windows: a Job Object with a per-process commit limit, assigned before the child gets its input;
    - macOS has no backstop.
  - A solve that outgrows the limit is answered with `CAD_RESULT_LIMIT` `reason` `memory` (`limit`, `mechanism`, `peak_mb`) and keeps no record. `mechanism` names the watchdog or the backstop that stopped it. In a sweep, that point is refused and the next point runs.
  - Because scipy's OpenBLAS exits the process when its buffers cannot be allocated, the child makes its buffers before the backstop applies. A limited child that still ends that way (exit code 1 with OpenBLAS's allocation message) is answered with the same refusal.
  - The margin and the backstop are provisional until more runs are measured. The Windows and macOS paths are written but not yet run.

## 한국어

- `simcase.studio`: **CAD 풀이 자식 프로세스가 스터디 메모리 한도 안에서 실행되고, 한도를 넘는 풀이는 거부됩니다.**
  - `cad_memory`는 풀이 자식 프로세스마다 한도를 넘겨 시작합니다. 자식 안의 감시 스레드가 20 ms마다 상주 메모리를 읽고, 한도에서 여유분(512 MB와 한도의 5 % 중 작은 값)을 뺀 값을 넘으면 실행을 거부합니다.
    - Linux는 상주 집합, macOS는 물리 사용량, Windows는 작업 집합을 읽습니다.
  - 감시는 최선 노력입니다. 한 번의 감시 간격 안에서 큰 할당 하나가 실행을 한도 너머로 보낸 뒤에 거부될 수 있습니다. 최악의 경우는 시스템이 강제하는 보조 한도(한도의 3배에 64 MB를 더한 값)가 막습니다.
    - Linux: 주소 공간 한도(RLIMIT_AS)에, 한도를 걸 때 자식이 예약했지만 상주하지 않은 주소 공간을 더함;
    - Windows: 자식이 입력을 받기 전에 프로세스별 커밋 한도를 둔 Job Object에 넣음;
    - macOS에는 보조 한도가 없습니다.
  - 한도를 넘는 풀이는 `CAD_RESULT_LIMIT` `reason` `memory`(`limit`, `mechanism`, `peak_mb`)로 답하고 기록을 남기지 않습니다. `mechanism`은 실행을 멈춘 감시 또는 보조 한도를 가리킵니다. 스윕에서는 그 점을 거부하고 다음 점을 실행합니다.
  - scipy의 OpenBLAS는 버퍼를 할당하지 못하면 프로세스를 끝내므로, 자식은 보조 한도를 걸기 전에 버퍼를 만들어 둡니다. 한도가 걸린 자식이 그래도 그렇게 끝나면(종료 코드 1과 OpenBLAS의 할당 실패 메시지) 같은 거부로 답합니다.
  - 여유분과 보조 한도는 더 많은 실행을 측정할 때까지 잠정 값입니다. Windows와 macOS 경로는 작성했지만 아직 실행하지 않았습니다.
