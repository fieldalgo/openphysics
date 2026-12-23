# Fixed

## English

- Studio: **a closed solid whose import is blocked cannot be ticked.** In the CAD import dialog, a closed solid with a note that blocks its import (a STEP length unit that is stated and cannot be read, `unit_unreadable`) could be ticked, and the worker then refused the import. Its row now has the status *Cannot be imported* (✕), its box is off, and the summary does not count it as importable.

## 한국어

- Studio: **가져오기가 막힌 닫힌 솔리드는 고를 수 없습니다.** CAD 가져오기 대화상자에서 가져오기를 막는 알림(적혀 있지만 읽을 수 없는 STEP 길이 단위, `unit_unreadable`)이 있는 닫힌 솔리드를 고를 수 있었고, 그러면 작업기가 가져오기를 거부했습니다. 이제 그 행은 상태가 *가져올 수 없음*(✕)이고 체크 상자가 꺼지며, 요약 줄도 가져올 수 있는 것으로 세지 않습니다.
