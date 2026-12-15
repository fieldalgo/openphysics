# Fixed

## English

- `simcase`: **a CAD solve child's memory watchdog reads its working set on Windows.** `cad_memory` called `GetCurrentProcess` and `GetProcessMemoryInfo` through `ctypes.windll` with no declared types, so the pseudo-handle `(HANDLE)-1` was passed on as a 32-bit int and the call failed on 64-bit Windows: the watchdog thread raised `OSError` on its first poll, and all ten child tests of `test_studio_cad_memory.py` errored at setup. It now uses its own `kernel32` with a `HANDLE` return type and declared arguments for `K32GetProcessMemoryInfo`, and raises the system's error when the call fails. Limits, thresholds and the Linux and macOS paths are unchanged.

## 한국어

- `simcase`: **Windows에서 CAD 풀이 자식의 메모리 감시가 작업 집합을 읽습니다.** `cad_memory`는 `GetCurrentProcess`와 `GetProcessMemoryInfo`를 형식 선언 없이 `ctypes.windll`로 불러, 의사 핸들 `(HANDLE)-1`이 32비트 int로 넘어가 64비트 Windows에서 호출이 실패했습니다. 감시 스레드가 첫 폴링에서 `OSError`를 냈고 `test_studio_cad_memory.py`의 자식 시험 10개가 모두 setup에서 오류였습니다. 이제 자체 `kernel32`에 `HANDLE` 반환 형식과 `K32GetProcessMemoryInfo`의 인자 형식을 선언해 쓰고, 호출이 실패하면 시스템 오류를 냅니다. 한계, 임계값, Linux와 macOS 경로는 그대로입니다.
