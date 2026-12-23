# Changed

## English

- CI: **every Ubuntu job installs system packages and meshloom through the shared actions.** The browser check's fonts and the three scheduled or manual suites no longer fetch full package lists, and four more jobs reuse meshloom's compiled kernel instead of building it. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **Ubuntu job이 모두 공용 action으로 시스템 패키지와 meshloom을 설치합니다.** 브라우저 검사의 글꼴과 예약 또는 수동으로 도는 세 검사가 패키지 목록을 전부 받지 않고, job 네 개가 meshloom 커널을 새로 빌드하지 않고 캐시를 씁니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
