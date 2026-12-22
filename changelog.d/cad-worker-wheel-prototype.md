# Added

## English

- `simcase`: **the CAD worker can be installed as a wheel (prototype).** `tools/studio_cad/build_wheel.py` packs the worker that `tools/studio_cad/build.py` builds, stripped of debug information, with its third-party notices into an `openphysics-cad-worker` platform wheel. Studio now looks for the worker in `OPENPHYSICS_CAD_WORKER`, then in an installed `openphysics-cad-worker` wheel, then on PATH. A new test replays and meshes a plate through Studio with the wheel's worker, and a draft workflow, run only on manual dispatch, builds the wheel for five platforms and tests it on each. The wheel is not published. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **CAD 작업자를 휠로 설치할 수 있습니다(시제품).** `tools/studio_cad/build_wheel.py`는 `tools/studio_cad/build.py`가 빌드한 작업자를 디버그 정보만 지워 제3자 고지와 함께 `openphysics-cad-worker` 플랫폼 휠로 묶습니다. Studio는 이제 `OPENPHYSICS_CAD_WORKER`, 설치된 `openphysics-cad-worker` 휠, PATH 순서로 작업자를 찾습니다. 새 시험은 휠의 작업자로 Studio에서 판을 재생하고 메시를 만들며, 수동 실행으로만 도는 초안 워크플로가 다섯 플랫폼용 휠을 만들어 각 플랫폼에서 시험합니다. 휠은 배포하지 않습니다. [작업 공간](packages/simcase/workspace.md).
