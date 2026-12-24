# Added

## English

- `simcase`: **the checks of `thermal.transient_buoyant2d`.** `tests/simcase/test_transient_buoyant_flow_documents.py` holds U1–U12 with the thresholds fixed before the code. A run equals one direct `solve_transient_buoyant_flow` call bit for bit, and so do its chunks against one chunk and a temperature table against the same callback. The SI document agrees with the nondimensional engine case to 1.2e-13 of the range, the steady limit with `thermal.buoyant2d` to 1.1e-11, and a 300 K shift to 3.2e-14 of the range. A failed step keeps the instants before it bit for bit, and the command line exits 2. Every injection is caught by its check, except that U10 cannot see an initial temperature in °C taken as K: both of its documents move alike (registered, not met; U3 catches it). The run estimate is 3.05 to 3.15 times below the measured time of a 32 × 32 cavity run (registered within a factor of 3, not met). See [transient buoyant flow documents](docs/packages/simcase/transient_buoyant_flow.md#validation).

## 한국어

- `simcase`: **`thermal.transient_buoyant2d`의 확인.** `tests/simcase/test_transient_buoyant_flow_documents.py`에 코드보다 먼저 정한 기준의 U1–U12가 있습니다. 실행 결과가 `solve_transient_buoyant_flow`를 한 번 직접 부른 결과와 비트 단위로 같고, 여러 조각으로 푼 결과와 한 조각으로 푼 결과, 온도 표와 같은 콜백도 비트 단위로 같습니다. SI 문서는 무차원 엔진 사례와 범위의 1.2e-13까지, 정상 극한은 `thermal.buoyant2d`와 1.1e-11까지, 300 K 이동은 범위의 3.2e-14까지 같습니다. 실패한 걸음은 그 전 시각을 비트 단위로 남기고 명령줄은 2로 끝납니다. 고장 주입은 저마다 자기 확인에 잡힙니다. 다만 초기 온도를 °C로 쓴 것을 K로 읽는 주입은 U10이 보지 못합니다. 두 문서가 똑같이 움직이기 때문입니다(등록했으나 미충족, U3이 잡음). 실행 추정은 32 × 32 공동 실행의 측정 시간보다 3.05–3.15배 작습니다(3배 이내로 등록, 미충족). [과도 부력 유동 문서](packages/simcase/transient_buoyant_flow.md#검증) 참고.
