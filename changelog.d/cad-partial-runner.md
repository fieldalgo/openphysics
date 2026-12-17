# Added

## English

- **A runner for the CAD partial recompute cases (stage 7d-2).** `test_cad_partial_runner.py` runs each registered case: the reusing run's record must equal a run with `"reuse": false` byte for byte apart from run and measured, and its reuse record must list exactly the case's reused and recomputed stages; the closed-form cases also judge their values. Without the pinned CAD worker and the compiled mesher the cases are skipped, as in the other CAD runners. [CAD partial recompute acceptance](docs/packages/simcase/cad_partial_acceptance.md).

## 한국어

- **CAD 부분 재계산(7d-2단계) 사례의 러너를 더했습니다.** `test_cad_partial_runner.py`가 등록된 사례를 하나씩 실행합니다: 재사용한 실행의 기록이 `"reuse": false` 실행과 run, measured 말고 바이트까지 같아야 하고, 재사용 기록이 사례의 재사용·다시 계산 단계를 그대로 적어야 하며, 닫힌 꼴 사례는 값도 판정합니다. 다른 CAD 러너처럼 고정된 CAD 작업자와 컴파일된 메셔가 없으면 건너뜁니다. [CAD 부분 재계산 수용 기준](packages/simcase/cad_partial_acceptance.md).
