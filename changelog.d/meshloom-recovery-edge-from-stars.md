# Changed

## English

- meshloom: **segment recovery tells whether a planned piece is already an edge from the stars it walks for the split point**, instead of a separate walk. A star never lists its own centre, so the answer is the same; pieces with no walked end still use the separate walk. With the four preceding changes (face table, PLC registrations, insphere scratch, segment point coordinates), on Linux with one thread, alternating three runs against the previous main: the synthetic fan and mixed readiness inputs at 3e5 faces take 0.935 and 0.833 times as long (medians 71.8 to 67.2 s and 78.0 to 65.0 s), the other ten readiness inputs at 1e5 and 3e5 faces 0.83 to 0.98 times. Run times on the same build varied by up to 24 % between measurement sessions in one container. Checked: every output equals the previous main's (12 readiness inputs, 342 rows of the comparison harness including the locked quality rows, nine phase-input digests); `tests/meshloom` and the kernel's Rust tests pass. Not checked: other operating systems and CPUs.

## 한국어

- meshloom: **선분 복원이 계획한 조각이 이미 변인지를, 나눌 점을 고르려고 걷는 star에서 판단합니다.** 그동안은 따로 한 번 더 걸었습니다. star는 자기 중심을 나열하지 않으므로 답이 같고, 걷는 끝이 없는 조각은 여전히 따로 걷습니다. 앞의 네 변경(면 표, PLC 등록, insphere 작업 영역, 선분 점 좌표)과 함께 Linux 1스레드에서 이전 main과 3회씩 번갈아 잰 결과: 면 3e5개 합성 fan·mixed 사전 점검 입력이 각각 0.935배, 0.833배 시간이 걸렸고(중앙값 71.8 → 67.2 s, 78.0 → 65.0 s), 면 1e5·3e5개의 다른 사전 점검 입력 10개는 0.83~0.98배였습니다. 같은 빌드의 실행 시간이 한 컨테이너 안에서도 측정 차례에 따라 최대 24 % 달랐습니다. 검사: 모든 출력이 이전 main과 같습니다(사전 점검 입력 12개, 잠금 품질 행을 포함한 비교 하네스 342행, 단계 입력 digest 9개). `tests/meshloom`과 커널 Rust 시험이 통과합니다. 미검증: 다른 운영체제와 CPU.
