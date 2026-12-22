# Fixed

## English

- CI: **the manual full-suite workflow records the runner's CPU count with `nproc --all`.** Plain `nproc` honours `OMP_NUM_THREADS`, which the job sets to 1, so the first run recorded 1 for 4-CPU runners; `lscpu` there gave the right count. [Development guide](docs/development.md#full-suite-on-newer-pythons-manual).

## 한국어

- CI: **수동 전체 시험 워크플로가 러너의 CPU 수를 `nproc --all`로 기록합니다.** 그냥 `nproc`는 job이 1로 둔 `OMP_NUM_THREADS`를 따르므로, 첫 실행은 CPU 4개인 러너에 1을 기록했습니다. 같은 실행의 `lscpu`는 바른 수를 주었습니다. [개발 안내](development.md#새-python에서-전체-시험수동).
