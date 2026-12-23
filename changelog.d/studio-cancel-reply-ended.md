# Fixed

## English

- simcase Studio: **cancelling a 2D physics or frame run no longer answers `"alive": true` for a process that has ended.** Two threads of the server collect the run's process, and the one that came second could take it for running. The cancel route now asks whether the process has ended, not who collected it.

## 한국어

- simcase Studio: **2D 물리 실행과 프레임 실행을 취소할 때, 이미 끝난 프로세스에 `"alive": true`라고 답하지 않습니다.** 서버의 두 스레드가 실행의 프로세스를 함께 거두는데, 늦은 쪽이 아직 도는 것으로 볼 수 있었습니다. 이제 취소 경로는 누가 거두었는지가 아니라 프로세스가 끝났는지를 묻습니다.
