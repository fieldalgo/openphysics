# Fixed

## English

- `simcase` Studio: **cancelling a 3D run frees Studio's one child slot before it replies.** The slot was freed only by the thread that reads the solve child's pipe, when its next poll woke; on Windows a child ended before it took its pipe's handle leaves no end of file there, and a run started right after a cancel was refused as busy ("Studio is already running one 3D heat model").

## 한국어

- `simcase` Studio: **3D 실행을 취소하면 답하기 전에 Studio의 자식 프로세스 자리 하나를 비웁니다.** 그 자리는 풀이 자식의 파이프를 읽는 스레드만, 다음 폴링이 깰 때 비웠습니다. Windows에서는 파이프 핸들을 받기 전에 끝난 자식이 파일 끝을 남기지 않아서, 취소 바로 뒤에 시작한 실행이 바쁘다고("Studio is already running one 3D heat model") 거절되었습니다.
