# Fixed

## English

- Studio CAD: **cancelling a run ends its mesher and its steady heat solve.** Both went on to their end, up to 180 s, and every run started meanwhile was refused as busy. Cancel now ends the process the run started, whichever it is, and answers once the compute slot is free, so the next run starts at once; other processes are left alone. The element count before meshing, which runs in the server itself, stops as well. This holds for studies at both element orders, for the steady heat run and for sweeps.

## 한국어

- Studio CAD: **실행을 취소하면 메시 생성기와 정상 열 풀이가 바로 끝납니다.** 전에는 둘 다 최대 180초 동안 끝까지 돌았고, 그동안 시작한 실행은 모두 계산 중이라며 거부되었습니다. 이제 취소는 그 실행이 시작한 프로세스를 끝내고 계산 자리가 빈 뒤에 답하므로 다음 실행이 바로 시작됩니다. 다른 프로세스는 건드리지 않습니다. 서버 안에서 하는 메시 전 요소 수 계산도 멈춥니다. 두 요소 차수의 연구, 정상 열 실행, 스윕에 모두 적용됩니다.
