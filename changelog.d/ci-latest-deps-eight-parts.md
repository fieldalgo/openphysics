# Changed

## English

- CI: **the `Latest dependencies` canary runs in eight parts with a 60-minute limit each, instead of one 90-minute job.** The boundary-panel tests merged on 2026-11-26 brought the non-slow suite to about 201 minutes of tests (Validate packages run 46212623560), so the scheduled runs of 2026-11-27, -28 and -29 were cancelled by the 90-minute limit with 10 to 19 % of the suite done, and, being cancelled, were not reported. Each part installs the newest dependencies and runs its share of the non-slow files by `tools/shards/openphysics_shard.py`; part 1 also runs the license check, the preflight groups and the forced-kernel files. No check is removed and the canary stays non-required. [Development guide](docs/development.md#latest-dependencies-canary).

## 한국어

- CI: **`Latest dependencies` 카나리가 90분짜리 job 하나 대신 60분 제한의 여덟 부분으로 돕니다.** 2026-11-26에 병합된 경계 패널 시험으로 non-slow 시험이 약 201분이 되어(Validate packages 실행 46212623560), 2026-11-27, -28, -29의 예약 실행이 10–19 %만 마친 채 90분 제한에 걸려 취소되었고, 취소였으므로 보고되지 않았습니다. 각 부분은 가장 새 의존성을 설치하고 `tools/shards/openphysics_shard.py`가 나눠 준 non-slow 파일 몫을 돌리며, 1번 부분은 라이선스 검사, 사전 검사 묶음, 강제 커널 파일도 돌립니다. 빠지는 검사는 없고 카나리는 여전히 필수가 아닙니다. [개발 안내](development.md#최신-의존성-카나리).
