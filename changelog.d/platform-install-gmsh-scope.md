# Fixed

## English

- CI: **`installed-origins.json` states whether the run executes Gmsh.** The installed consumer `tools/wheel_consumers/test_platform_install.py` wrote `"external_gmsh": "not executed; parser/import coverage only"` in every job, also in the Windows consumers job whose `--gmsh` step (`installed-gmsh`) runs Gmsh and whose `environment.json` said `executed last, by installed-gmsh`. `tools/check_platform_install.py` now passes that same text to the consumer (`OPENPHYSICS_EXTERNAL_GMSH`), so both reports agree. Checks and test selection are unchanged. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **`installed-origins.json`이 그 실행이 Gmsh를 실행하는지를 적습니다.** 설치 소비자 `tools/wheel_consumers/test_platform_install.py`는 모든 작업에서 `"external_gmsh": "not executed; parser/import coverage only"`를 썼습니다. `--gmsh` 단계(`installed-gmsh`)가 Gmsh를 실행하고 `environment.json`이 `executed last, by installed-gmsh`라고 적는 Windows 소비자 작업도 마찬가지였습니다. 이제 `tools/check_platform_install.py`가 같은 문구를 소비자에게 넘기므로(`OPENPHYSICS_EXTERNAL_GMSH`) 두 보고가 일치합니다. 검사와 시험 선택은 그대로입니다. [개발 안내](development.md#ci가-돌리는-것).
