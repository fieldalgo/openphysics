# Fixed

## English

- Studio CAD: `measured.max_rss_mb` is the solve child's own peak memory (`VmHWM` on Linux). It used `getrusage(RUSAGE_SELF)`, which Linux carries over from the parent at `exec`, so a child of a large server reported the server's peak.

## 한국어

- Studio CAD: `measured.max_rss_mb`가 풀이 자식 프로세스 자신의 최대 메모리(Linux의 `VmHWM`)가 되었습니다. 이전에는 `getrusage(RUSAGE_SELF)`를 썼는데, Linux가 이 값을 `exec` 때 부모에게서 이어받기 때문에 큰 서버의 자식은 서버의 최대값을 보고했습니다.
