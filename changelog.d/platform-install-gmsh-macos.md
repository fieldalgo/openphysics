# Changed

## English

- CI: **the macOS installed-package consumers job also runs gmshio's Gmsh cases with real Gmsh** (`--gmsh`, check `installed-gmsh`), as the Windows one does: the pinned `gmsh` wheel installed last, the licenses audited again, the wheel not on PATH and the temporary folder under a name that is not ASCII, with no skip allowed. No other job ran Gmsh on macOS, so the macOS wheel's launcher and its `libgmsh` dylib were not checked. On Windows the step took 22 s (install 3.9 s, license audit 7.1 s, 400 cases 11.4 s); the macOS consumers job's commands took 1007 s in run 47513650875. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **macOS 설치 패키지 소비자 작업도 gmshio의 Gmsh 사례를 실제 Gmsh로 실행합니다**(`--gmsh`, 검사 `installed-gmsh`). Windows와 같이 고정된 `gmsh` 휠을 마지막에 설치하고 라이선스를 다시 감사하며, 휠이 PATH에 없고 임시 폴더가 ASCII가 아닌 이름 아래에 있는 상태에서 skip 없이 실행합니다. macOS에서 Gmsh를 실행하는 작업이 없어 macOS 휠의 런처와 `libgmsh` dylib는 확인되지 않았습니다. Windows에서 이 단계는 22초(설치 3.9초, 라이선스 감사 7.1초, 400건 11.4초)였고, macOS 소비자 작업의 명령은 실행 47513650875에서 1007초였습니다. [개발 안내](development.md#ci가-돌리는-것).
