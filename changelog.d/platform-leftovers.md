# Fixed

## English

- **Windows: a multiphysics sweep is not ended by a program that reads its files.** Windows refuses to replace a file that is open, so Studio's
  sweep page, a spreadsheet or a virus scanner that had `summary.json` or `sweep.csv` open when a point ended could end the whole sweep with
  "Access is denied". It is tried again now, and a file that stays open does not stop the points: they are all solved and saved, and the
  sweep ends with a message that names the file and where its newest content is; `simcase run` prints it without a traceback.
- **Windows: removing a sweep in Studio removes all of it or nothing.** With one of its files open, the rest was removed and the remainder stayed
  for good. The page now says that a file is open. A sweep whose state is read in the moment it is replaced is no longer shown as failed.
  Solving the remaining points of a sweep says so too, where a file of a point that is solved again is open.
  A sweep that ends while its state file is open is over, and the next one can start; it stayed "running" until Studio was closed.
- **Windows: a run of Studio whose process ends while it starts ends as failed.** It stayed "running" for good, and no other run of its kind
  could start until it was cancelled. This is so for fits, 2D physics, frames, load paths of shells, particles and rays, and sweeps.
- A 3D run cancelled in Studio just before its solve starts frees its place at once; the next run could be refused for a moment.
- **macOS and Windows: the memory left is read, as on Linux.** With `--workers`, the number of processes of a sweep is bounded by it on both,
  and Studio's sweep page says how much is free. On macOS a direct
  magnetostatic solve that needs more than 1.5 times the memory available is refused before it starts, and from 0.6 times on a note is printed; on both
  the optional mesh check of solids, the direct fallback of a transient 3D eddy-current run and the stability count of a 3D load path
  take it into account, and on Windows an iterative 3D flow is compared with the computer's memory. No answer and no default changes.

## 한국어

- **Windows: 다중물리 훑기가 그 파일을 읽는 프로그램 때문에 끝나지 않습니다.** Windows는 열린 파일을 바꾸지 못하게 합니다. 그래서 점이 끝나는 순간 Studio의 훑기 화면,
  표 프로그램, 백신이 `summary.json`이나 `sweep.csv`를 열고 있으면 훑기 전체가 "액세스가 거부되었습니다"로 끝날 수 있었습니다. 이제 다시 시도하며, 계속
  열려 있는 파일이 있어도 점은 모두 풀고 저장한 뒤 그 파일의 이름과 새 내용이 있는 곳을 알리며 끝납니다. `simcase run`은 이 글을 오류 추적 없이 냅니다.
- **Windows: Studio에서 훑기를 지우면 전부 지우거나 하나도 지우지 않습니다.** 전에는 파일 하나가 열려 있으면 나머지만 지워지고 남은 것은 계속 남았습니다. 이제 열린 파일이 있다고
  알립니다. 상태 파일을 바꾸는 순간에 읽어도 실패로 보이지 않습니다. 남은 점을 이어서 풀 때도 다시 풀 점의 파일이 열려 있으면 그렇게 알립니다.
  끝나는 순간 상태 파일이 열려 있던 훑기도 끝난 것으로 보고 다음 훑기를 시작할 수 있습니다. 전에는 Studio를 끌 때까지 "도는 중"으로 남았습니다.
- **Windows: 시작하다가 프로세스가 끝난 Studio 실행은 실패로 끝납니다.** 전에는 계속 "도는 중"으로 남아, 취소하기 전에는 같은 종류의 다른 실행을 시작할 수 없었습니다. 맞춤, 2D 물리,
  골조, 셸의 하중 경로, 입자와 광선, 훑기가 그렇습니다.
- Studio에서 3D 실행을 풀이가 시작되기 직전에 취소하면 자리를 바로 비웁니다. 전에는 다음 실행이 잠깐 거절될 수 있었습니다.
- **macOS와 Windows: 남은 메모리를 Linux처럼 읽습니다.** 두 시스템에서 `--workers`로 도는 훑기의 프로세스 수가 그만큼으로 줄어들고, Studio의 훑기 화면이 빈 메모리를 알립니다. macOS에서는 쓸 수 있는 메모리의 1.5배보다 많이 드는
  직접 정자기 풀이를 시작하기 전에 거절하고, 0.6배부터는 알림을 냅니다. 두 시스템에서 고체의 선택 메시 확인, 과도 3D 와전류의 직접 대체 풀이, 3D 하중 경로의 안정성
  세기가 이를 고려하고, Windows에서는 3D 유동의 반복 풀이를 컴퓨터의 메모리와 견줍니다. 답과 기본값은 바뀌지 않습니다.
