# Fixed

## English

- Studio CAD: **a CAD worker that ends without an answer is reported as that**, with `CAD_WORKER` `reason` `stopped` and its `exit` code, for listing, replay, meshing, export and upgrade. It read as "The CAD worker could not build the model", as if the model were at fault; Studio now says that the program failed and asks for a report.

## 한국어

- Studio CAD: **답 없이 끝난 CAD 작업기를 그대로 알립니다.** 목록, 재생, 메시, 내보내기, 업그레이드에서 `CAD_WORKER` `reason` `stopped`와 종료 코드 `exit`를 줍니다. 전에는 "CAD 작업기가 모델을 만들지 못했습니다"로 나와 모델 탓처럼 읽혔습니다. 이제 Studio는 프로그램이 실패했다고 말하고 알려 달라고 합니다.
