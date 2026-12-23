# Changed

## English

- CI: **the fast tier of pull requests also leaves out tests that inherit a slow solve.** Leaving out a slow test handed its shared solve to the next test, up to 19 minutes, and a file counted as having no time left piled 162 files into one part (36 minutes, the others at most 22). The list now follows such solves, tests that share a module fixture with one are left out as a group, and every file counts at least a second. Main pushes still run every test. [The fast tier](docs/development.md#what-ci-runs).

## 한국어

- CI: **pull request의 빠른 시험에서 느린 풀이를 떠안는 시험도 뺍니다.** 느린 시험을 빼면 함께 쓰던 풀이를 다음 시험이 떠안아 최대 19분이 걸렸고, 남은 시간이 없다고 센 파일 때문에 한 부분에 파일 162개가 몰렸습니다(36분, 나머지는 최대 22분). 이제 목록이 그런 풀이를 따라가고, 모듈 fixture를 함께 쓰는 시험은 한꺼번에 빼며, 파일마다 최소 1초로 셉니다. main push는 전처럼 모든 시험을 돌립니다. [빠른 시험](development.md#ci가-돌리는-것).
