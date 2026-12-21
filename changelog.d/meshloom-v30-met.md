# Changed

## English

- `meshloom`: the [acceptance record](docs/packages/meshloom/acceptance.md) grades V30 as met from the `meshloom wheels` workflow run 50873450340 on main `42233693`. All five meshloom wheels passed on their own runners with Python 3.12 and 3.15, as did the sdist on Linux, macOS and Windows: 1,640 tests per install, with no skip under `tests/meshloom`. The same five Gmsh round-trip tests under `tests/meshine` were skipped, because they need Gmsh. The installs without the kernel passed their checks. The record is re-graded on main `42233693` after four refinement commits: the 28 meshes its values come from are bitwise the same, its tests pass there and V14 takes 112.1 s (109.7 s before). The version-1 verdict is now accepted, for that code.

## 한국어

- `meshloom`: [수용 기록](packages/meshloom/acceptance.md)이 main `42233693`의 `meshloom wheels` 워크플로 실행 50873450340으로 V30을 충족으로 판정합니다. meshloom 휠 다섯 개를 각자 러너에서 Python 3.12와 3.15로 설치한 경우와 Linux, macOS, Windows에서 sdist로 설치한 경우가 모두 통과했습니다. 설치마다 시험 1,640개를 통과했고 `tests/meshloom`에서는 skip이 없었습니다. `tests/meshine`의 Gmsh 왕복 시험 같은 5개는 Gmsh가 필요해 skip되었습니다. 커널 없는 설치도 확인을 통과했습니다. 세분화 커밋 네 개가 들어온 뒤 기록을 main `42233693`에서 다시 판정했습니다. 값이 나온 메시 28개는 비트 단위로 같고, 시험은 그곳에서 통과하며, V14는 112.1 s(전에는 109.7 s)입니다. 버전 1 판정은 이제 그 코드에 대해 수용함입니다.
