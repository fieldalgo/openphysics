# Added

## English

- Release checks: **the CAD worker's wheel is checked like the other distributions.** `check_distributions.check_cad_worker_wheel` requires exactly the package, the executable and the notices, byte-identical to the checkout, one release platform tag and no glibc newer than it; `--assemble` and `audit_distribution_artifacts.py` accept the worker's wheels (all five platforms when any is present). `check_licenses.py` finds a first-party executable by its machine-code header as well as by its name, and lists `openphysics-cad-worker` with its notices. `check_release_version.py` keeps the wheel package's new `__version__` in lockstep. The new `tools/check_cad_worker_wheels.py` installs a platform's wheel into a fresh venv and runs the CAD worker and Studio CAD tests with no skip (the tests that need the wheel are `tools/studio_cad/wheel_checks.py`, which only this tool runs); the manual `CAD worker wheels` workflow runs it on five platforms. Nothing is published. [Development](docs/development.md).

## 한국어

- 릴리스 검사: **CAD 작업자 휠을 다른 배포물처럼 검사합니다.** `check_distributions.check_cad_worker_wheel`은 패키지·실행 파일·고지만 정확히 들어 있고 체크아웃과 바이트가 같으며, 릴리스 플랫폼 태그가 하나이고 그보다 새 glibc를 요구하지 않을 것을 요구합니다. `--assemble`과 `audit_distribution_artifacts.py`는 작업자 휠을 받습니다(하나라도 있으면 다섯 플랫폼 모두). `check_licenses.py`는 자체 실행 파일을 이름뿐 아니라 기계어 머리로도 찾고, `openphysics-cad-worker`를 고지와 함께 목록에 둡니다. `check_release_version.py`는 휠 패키지의 새 `__version__`을 lockstep으로 맞춥니다. 새 `tools/check_cad_worker_wheels.py`는 플랫폼 휠을 새 venv에 설치하고 CAD 작업자·Studio CAD 시험을 skip 없이 돌리며(휠이 있어야 하는 시험은 이 도구만 돌리는 `tools/studio_cad/wheel_checks.py`), 수동 `CAD worker wheels` 워크플로가 다섯 플랫폼에서 그것을 실행합니다. 아무것도 발행하지 않습니다. [개발](development.md).
