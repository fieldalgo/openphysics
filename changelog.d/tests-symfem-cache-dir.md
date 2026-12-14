# Changed

## English

- Tests: **the symfem crosschecks create symfem's cache folder before importing it.** symfem 2025.12.0 makes its cache folder with a non-recursive `os.mkdir` when it is imported, so the import fails where a parent folder is missing, as on a fresh Windows Server 2022 runner (`AppData\Local\symfem\symfem\Cache`; 5 setup errors). `require_tool("symfem")` now creates that folder, with its parents, first. Reproduced on Linux with `XDG_CACHE_HOME` set to a missing nested path: 5 errors before, 5 passed after.

## 한국어

- 테스트: **symfem 교차 검증이 symfem을 가져오기 전에 그 캐시 폴더를 만듭니다.** symfem 2025.12.0은 가져올 때 캐시 폴더를 재귀가 아닌 `os.mkdir`로 만들어, 상위 폴더가 없으면 가져오기가 실패합니다. 새 Windows Server 2022 러너가 그렇습니다(`AppData\Local\symfem\symfem\Cache`, 준비 오류 5개). 이제 `require_tool("symfem")`이 먼저 상위 폴더까지 그 폴더를 만듭니다. Linux에서 `XDG_CACHE_HOME`을 없는 중첩 경로로 두고 재현했습니다: 고치기 전 오류 5개, 고친 뒤 통과 5개.
