# Fixed

## English

- CI: **the G1-P jobs copy the footprint test module, and the main-only test checks every job's lazy imports.** A test in `tests/simcase/test_geometry_engine3d_extrude.py` imports `test_geometry_engine3d_footprint` inside its body; `geometry3d-full-g1p-prisms-1` ran the file from a copy without it and failed with `ModuleNotFoundError`. Both G1-P jobs now copy that module and the digests file it reads, and `tools/tests/test_main_only_split.py` requires, for every job, that each module and data file a copied module imports or names, inside a test or not, is copied too. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **G1-P job이 footprint 시험 모듈을 복사하고, main 전용 시험이 모든 job의 지연 import를 확인합니다.** `tests/simcase/test_geometry_engine3d_extrude.py`의 한 시험이 본문 안에서 `test_geometry_engine3d_footprint`를 import하는데, `geometry3d-full-g1p-prisms-1`은 그것 없이 사본에서 파일을 돌려 `ModuleNotFoundError`로 실패했습니다. 이제 두 G1-P job이 그 모듈과 그것이 읽는 digests 파일을 복사하며, `tools/tests/test_main_only_split.py`는 모든 job에서 복사한 모듈이 시험 안이든 밖이든 import하거나 이름을 적는 모듈과 데이터 파일이 함께 복사되는지 요구합니다. [개발 안내](development.md#ci가-돌리는-것).
