# Changed

## English

- `meshloom`: the [acceptance record](docs/packages/meshloom/acceptance.md) grades V30 as met from the `meshloom wheels` workflow run 50864756190 on main `fe3858ac`. All five meshloom wheels passed on their own runners with Python 3.12 and 3.15, as did the sdist on Linux, macOS and Windows: 1,639 tests per install, with no skip under `tests/meshloom`. The same five Gmsh round-trip tests under `tests/meshine` were skipped, because they need Gmsh. The installs without the kernel passed their checks. The version-1 verdict is now accepted, for the graded code; meshloom changes after `fe3858ac` are not graded there.

## 한국어

- `meshloom`: [수용 기록](packages/meshloom/acceptance.md)이 main `fe3858ac`의 `meshloom wheels` 워크플로 실행 50864756190으로 V30을 충족으로 판정합니다. meshloom 휠 다섯 개를 각자 러너에서 Python 3.12와 3.15로 설치한 경우와 Linux, macOS, Windows에서 sdist로 설치한 경우가 모두 통과했습니다. 설치마다 시험 1,639개를 통과했고 `tests/meshloom`에서는 skip이 없었습니다. `tests/meshine`의 Gmsh 왕복 시험 같은 5개는 Gmsh가 필요해 skip되었습니다. 커널 없는 설치도 확인을 통과했습니다. 버전 1 판정은 이제 판정한 코드에 대해 수용함입니다. `fe3858ac` 뒤의 meshloom 변경은 거기서 판정하지 않았습니다.
