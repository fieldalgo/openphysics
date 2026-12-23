# Changed

## English

- `simcase run` prints every unacknowledged warning the run raised that the document's check had not, and `--strict` exits 3 for any of them, with the results written. Before, only `W-P1-LOCKING` counted, so a warning a kind raises during its run ended with 0 under `--strict`.

## 한국어

- `simcase run`은 문서 검사에서 나오지 않았는데 실행이 낸, 확인하지 않은 경고를 모두 출력하고, `--strict`는 그중 하나라도 있으면 결과를 쓴 채 3으로 끝납니다. 전에는 `W-P1-LOCKING`만 셌으므로, 종류가 실행 중에 낸 경고는 `--strict`에서도 0으로 끝났습니다.
