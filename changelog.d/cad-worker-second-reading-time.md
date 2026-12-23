# Fixed

## English

- Studio CAD worker: **a solid refused near the end of a request's time keeps its refusal when it is not the first one of its file.** With `"surfaces": "analytic"`, a refused solid is read again as the file writes it, unless less time is left than the first reading took. For a second solid of the same file that first reading is short, because the file is already in memory. The worker could then start reading the whole file as written with too little time left, and the user got a timeout instead of the reason. It now compares with the reading of the whole file.

## 한국어

- Studio CAD 작업자: **요청 시간이 거의 끝날 때 거절된 솔리드는, 파일의 첫 솔리드가 아니어도 거절 사유를 그대로 알려 줍니다.** `"surfaces": "analytic"`에서 거절된 솔리드는 파일에 쓰인 대로 한 번 더 읽지만, 남은 시간이 첫 읽기에 걸린 시간보다 짧으면 읽지 않습니다. 같은 파일의 두 번째 솔리드는 파일이 이미 메모리에 있어 첫 읽기가 짧습니다. 그래서 남은 시간이 모자라는데도 쓰인 그대로의 파일 전체를 읽기 시작해, 사용자가 사유 대신 시간 초과를 받을 수 있었습니다. 이제 파일 전체를 읽는 데 걸린 시간과 비교합니다.
