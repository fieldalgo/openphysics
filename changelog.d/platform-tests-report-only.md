# Added

## English

- CI: **a weekly, report-only run of the non-slow suite on macOS and Windows.** The new `Platform tests (report only)` workflow runs `-m "not slow"` on `macos-15` and `windows-2022` every Saturday and on manual dispatch, in eight parts per platform, with the same pins as the Linux source jobs. It is not a required check: pushes and pull requests do not trigger it, it gates nothing, and its own concurrency group does not touch the main validation. Until a run has been read, the full suite on macOS and Windows stays unverified; only the installed acceptance of `platform-install.yml` is verified there. [Development guide](docs/development.md#platform-tests-report-only).

## 한국어

- CI: **macOS와 Windows에서 non-slow 시험을 매주 보고 전용으로 돌립니다.** 새 `Platform tests (report only)` 워크플로가 `macos-15`와 `windows-2022`에서 매주 토요일과 수동 실행 때 `-m "not slow"`를 플랫폼마다 여덟 부분으로, Linux 소스 job과 같은 고정 버전으로 돌립니다. 필수 검사가 아닙니다. push나 PR로 실행되지 않고 아무것도 막지 않으며, 자체 동시성 그룹이라 main 검증에 영향을 주지 않습니다. 실행 결과를 읽기 전까지 macOS와 Windows의 전체 시험은 검증되지 않은 상태이고, 그곳에서 검증된 것은 `platform-install.yml`의 설치 수용뿐입니다. [개발 안내](development.md#플랫폼-시험보고-전용).
