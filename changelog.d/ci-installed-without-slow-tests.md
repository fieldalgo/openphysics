# Changed

## English

- CI: **the installed parts of main leave out the slow tests, and the source parts have their runners.** Thirty-six source, four CAD and sixteen installed parts replace 25, 3 and 28. Every slow test still runs in the source parts; none of them opened a file of the wheels that the other installed tests had not. The repository variable `INSTALLED_SLOW_TESTS=run` brings them back. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **main의 설치 부분은 느린 시험을 빼고, 그 러너를 소스 부분이 씁니다.** 소스 25, CAD 3, 설치 28부분이 36, 4, 16부분이 됩니다. 느린 시험은 소스 부분에서 전처럼 모두 돕니다. 나머지 설치 시험이 열지 않은 wheel 파일을 여는 느린 시험은 없었습니다. 저장소 변수 `INSTALLED_SLOW_TESTS=run`으로 되돌립니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
