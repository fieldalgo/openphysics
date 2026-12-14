# Added

## English

- CI: a new workflow, `CAD on macOS and Windows` (`.github/workflows/cad-platforms.yml`), builds the Studio CAD worker from the pinned SolidCraft commit on macOS (arm64) and Windows and runs nine CAD acceptance cases there (stages 4, 5a, 6a, 6b and 6c), failing on any skip. It runs on manual dispatch and on `main` pushes that touch the worker, the Studio server, meshloom or the CAD cases, and is not a required check. [Docs](docs/development.md#cad-on-macos-and-windows).

## 한국어

- CI: 새 워크플로 `CAD on macOS and Windows`(`.github/workflows/cad-platforms.yml`)가 macOS(arm64)와 Windows에서 고정된 SolidCraft 커밋으로 Studio CAD 작업기를 빌드하고, 그 OS에서 CAD 수용 사례 아홉 개(4·5a·6a·6b·6c단계)를 돌립니다. 건너뛴 사례가 하나라도 있으면 실패합니다. 수동 실행과, 작업기·Studio 서버·meshloom·CAD 사례를 건드리는 `main` 푸시에서 돌며 필수 검사가 아닙니다. [문서](development.md#macoswindows의-cad).
