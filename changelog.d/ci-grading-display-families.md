# Added

## English

- CI: **main pushes run the distance grading, its scikit-fem cross-check and the display fixes in full.** A new main-only job, `geometry3d-full-grading`, runs `tests/simcase/test_mesh3d_estimate_grading.py`, `test_mesh3d_estimate_work.py` and `test_mesh3d_grading_visibility.py` with `OPENPHYSICS_GEOMETRY3D_FULL=1`, and X3 with its M1 against scikit-fem, which must run rather than skip; `geometry3d-full-curved-builders` also runs the display fixes N1, N2 and the far documents in full. The thermal.steady3d and 3D geometry pages no longer say that no CI job runs these checks. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **main push가 거리 등급, 그 scikit-fem 대조, 표시 수정을 전부 돌립니다.** 새 main 전용 job `geometry3d-full-grading`이 `OPENPHYSICS_GEOMETRY3D_FULL=1`로 `tests/simcase/test_mesh3d_estimate_grading.py`, `test_mesh3d_estimate_work.py`, `test_mesh3d_grading_visibility.py`를, 그리고 건너뛰지 않고 반드시 실행해야 하는 scikit-fem 대조 X3와 그 M1을 돌립니다. `geometry3d-full-curved-builders`도 표시 수정 N1, N2, 먼 문서를 전부 돌립니다. thermal.steady3d와 3D 형상 문서는 이제 이 검사를 돌리는 CI job이 없다고 적지 않습니다. [개발 안내](development.md#ci가-돌리는-것).
