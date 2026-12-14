# Changed

## English

- `simcase` Studio CAD worker: **projecting a point onto a curved edge no longer copies the whole body.** Sampling projects many points onto each edge that is neither a line nor a circle (an intersection or B-spline edge). Until now each projection used the kernel's members query, which snapshots and rolls back the whole B-rep on every call. It now uses the kernel's read-only closest point on the edge, `edge_closest_point`. The points are the same: the worker's `--plc` output is byte-identical over the 490 runs of the 195 corpus fixtures and for the external parts X1, X2 and X3 at h 2 to 20. On X3 (NIST CTC-05, 208 faces) the worker's time goes from 15.6–15.9 s to 9.3–10.2 s at h 8, 10 and 12 on an idle 4-CPU Linux machine. Under load it had reached the Studio worker limit of 20.9 s.

## 한국어

- `simcase` Studio CAD 작업기: **곡선 모서리에 점을 투영할 때 더 이상 바디 전체를 복사하지 않습니다.** 샘플링은 직선도 원도 아닌 모서리(교선이나 B-스플라인 모서리)마다 많은 점을 투영합니다. 지금까지는 투영마다 커널의 멤버 질의를 썼는데, 이 질의는 호출할 때마다 B-rep 전체를 스냅숏하고 되돌렸습니다. 이제 커널의 읽기 전용 모서리 최근접점 `edge_closest_point`를 씁니다. 점은 같습니다. 코퍼스 픽스처 195개의 실행 490개와 외부 부품 X1·X2·X3(h 2–20)에서 작업기의 `--plc` 출력이 바이트 단위로 같습니다. X3(NIST CTC-05, 면 208개)에서 작업기 시간은 유휴 4-CPU Linux에서 h 8·10·12 기준 15.6–15.9초에서 9.3–10.2초로 줄었습니다. 부하가 걸리면 이전 시간은 Studio 작업기 한도 20.9초에 이르렀습니다.
