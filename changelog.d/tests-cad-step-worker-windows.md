# Changed

## English

- Tests: **the STEP route tests' stand-in worker runs on Windows.** It was a `#!/bin/sh` script, which Windows cannot start, so every route that reached it read "The SolidCore worker could not return a valid reply" (12 Windows Server 2022 failures). On Windows the stand-in is now a `.bat` file that runs the same Python script; the server runs it as it runs any worker path. The product code is unchanged.

## 한국어

- 테스트: **STEP 경로 테스트의 대역 작업기가 Windows에서 돕니다.** 대역 작업기가 Windows가 실행할 수 없는 `#!/bin/sh` 스크립트여서, 작업기까지 가는 모든 경로가 "The SolidCore worker could not return a valid reply"를 받았습니다(Windows Server 2022 실패 12개). 이제 Windows에서는 같은 Python 스크립트를 돌리는 `.bat` 파일을 쓰고, 서버는 다른 작업기 경로처럼 그것을 실행합니다. 제품 코드는 그대로입니다.
