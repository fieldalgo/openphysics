# Changed

## English

- **The stage 7d transfer cases skip like the other CAD cases when the CAD worker is missing.** `tests/simcase/test_cad_transfer_runner.py` was written before the implementation and had no skip guard, so on systems without the pinned CAD worker its cases failed with `CAD_WORKER` instead of being skipped. They now use the same guard as the other CAD runners: without the worker and the compiled mesher they are skipped, and a skip is not a pass. Expectations are unchanged, and the CAD workflow on macOS and Windows, which builds the worker, still runs them. [Development](docs/development.md#cad-on-macos-and-windows).

## 한국어

- **7d단계 전달 사례가 CAD 작업기가 없으면 다른 CAD 사례처럼 건너뜁니다.** `tests/simcase/test_cad_transfer_runner.py`는 구현보다 먼저 써서 건너뜀 가드가 없었으므로, 고정된 CAD 작업기가 없는 시스템에서는 사례가 건너뛰어지지 않고 `CAD_WORKER`로 실패했습니다. 이제 다른 CAD 러너와 같은 가드를 씁니다. 작업기와 컴파일된 메셔가 없으면 건너뛰며, 건너뜀은 통과가 아닙니다. 기대값은 그대로이고, 작업기를 빌드하는 macOS·Windows CAD 워크플로는 여전히 이 사례를 돌립니다. [개발](development.md#macoswindows의-cad).
