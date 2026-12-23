# Changed

## English

- `meshloom`: **large meshes take about 30 % less time on one thread, and `threads` now speeds up smoothing too.** The flip passes after the first visit only what changed, and give up a flip that cannot be accepted before the exact tests. Meshes are the same to the last bit, for any number of threads.
- Studio CAD: **a mesh takes up to four threads**, no more than the processors it may use. A chip package of 1.2 million tetrahedra took 109 s instead of 202 s on a 4-core machine.

## 한국어

- `meshloom`: **큰 메시의 시간이 스레드 하나에서 약 30 % 줄었고, `threads`가 이제 점을 고르게 옮기는 단계도 빠르게 합니다.** 둘째부터의 flip 회차는 바뀐 곳만 보고, 받아들일 수 없는 flip은 정확한 검사 전에 그만둡니다. 메시는 스레드 수와 무관하게 마지막 비트까지 같습니다.
- Studio CAD: **메시 하나가 스레드를 최대 4개 씁니다.** 쓸 수 있는 프로세서 수를 넘지 않습니다. 사면체 120만 개인 칩 패키지가 4코어 기계에서 202초 대신 109초 걸렸습니다.
