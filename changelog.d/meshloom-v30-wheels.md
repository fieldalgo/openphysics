# Added

## English

- CI: the manual `meshloom wheels` workflow (`.github/workflows/meshloom-wheels.yml`) builds the release files with `release.yml`'s own build, kernel and assemble jobs (a test fails if the copy drifts). It then installs meshloom's five platform wheels on their own runners with Python 3.12 and 3.15, and meshloom's sdist on Linux, macOS and Windows, and runs the mesher tests there with `tools/check_meshloom_wheels.py`, an install without the kernel included. This grades V30 of the [3D plan](docs/packages/meshine/validation3d.md). It uploads and releases nothing. See the [development guide](docs/development.md).

## 한국어

- CI: 수동 `meshloom wheels` 워크플로(`.github/workflows/meshloom-wheels.yml`)는 `release.yml`의 build, kernel, assemble job을 그대로 써서 릴리스 파일을 만듭니다(옮긴 job이 달라지면 시험이 실패). 그다음 meshloom 플랫폼 휠 다섯 개를 각자 러너에서 Python 3.12와 3.15로, sdist를 Linux, macOS, Windows에서 설치하고, `tools/check_meshloom_wheels.py`로 그곳에서 커널 없는 설치까지 포함해 메셔 시험을 돌립니다. [3D 계획](packages/meshine/validation3d.md)의 V30을 판정합니다. 아무것도 올리거나 릴리스하지 않습니다. [개발 안내](development.md)를 보세요.
