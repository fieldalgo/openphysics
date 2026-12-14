# Changed

## English

- Tests: **the 3D elasticity studies, EC10 and FE11 measure peak memory on Windows, and a spawned child that dies is reported at once.** They imported the POSIX-only `resource` module; in the spawned children of `test_elasticity3d_refsol_mixed.py` and `test_elasticity3d_refsol_convergence.py` the import sat outside the child's `try`, so on Windows Server 2022 the child died without a reply and the parent, still holding the child's end of the pipe, waited for its two-hour `poll` until the 90-minute job limit cancelled two of eight parts. A test helper, `tests/_support/process_memory.py`, now gives the peak resident memory in bytes (Linux `ru_maxrss` × 1024 as before, macOS `ru_maxrss`, Windows the peak working set), sets the address-space limit only where `resource` exists (elsewhere a run that asks for one fails as not run, naming the platform), and runs the spawned children with the parent's copy of the child's pipe end closed, so a child that exits without a reply fails the test at once with its exit code. Linux values and thresholds are unchanged.

## 한국어

- 테스트: **3D 탄성 연구, EC10, FE11이 Windows에서도 최대 메모리를 재고, 죽은 spawn 자식 프로세스를 바로 보고합니다.** 이 테스트들은 POSIX 전용 `resource` 모듈을 가져왔습니다. `test_elasticity3d_refsol_mixed.py`와 `test_elasticity3d_refsol_convergence.py`의 spawn 자식에서는 그 가져오기가 자식의 `try` 밖에 있어, Windows Server 2022에서 자식이 답 없이 죽었고 자식 쪽 파이프 끝을 쥔 부모는 2시간짜리 `poll`을 기다리다 90분 작업 한도에 8개 부분 중 2개가 취소되었습니다. 테스트 도우미 `tests/_support/process_memory.py`가 이제 최대 상주 메모리를 바이트로 주고(Linux는 예전처럼 `ru_maxrss` × 1024, macOS는 `ru_maxrss`, Windows는 최대 작업 집합), 주소 공간 한도는 `resource`가 있을 때만 걸며(없으면 한도를 요구한 실행이 플랫폼 이름과 함께 실행 안 됨으로 실패), 부모가 가진 자식 쪽 파이프 끝을 닫고 spawn 자식을 돌려 답 없이 끝난 자식은 종료 코드와 함께 바로 테스트를 실패시킵니다. Linux 값과 문턱은 그대로입니다.
