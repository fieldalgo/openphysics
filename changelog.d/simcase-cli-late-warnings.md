# Changed

## English

- `simcase run` prints every unacknowledged warning the run raised that the document's check had not, and `--strict` exits 3 for any of them, with the results written. Before, only `W-P1-LOCKING` counted, so a 3D acoustic run above the cut-on, or with too long an element in the foam, printed nothing and ended with 0 under `--strict`. A 3D acoustic run now also prints, per frequency, the porous dissipation and the sound absorption coefficient.

## 한국어

- `simcase run`은 문서 검사에서 나오지 않았는데 실행이 낸, 확인하지 않은 경고를 모두 출력하고, `--strict`는 그중 하나라도 있으면 결과를 쓴 채 3으로 끝납니다. 전에는 `W-P1-LOCKING`만 셌으므로, 차단 주파수 위나 폼 안의 요소가 너무 긴 3D 음향 실행은 아무것도 출력하지 않았고 `--strict`에서도 0으로 끝났습니다. 3D 음향 실행은 이제 주파수마다 다공성 소산과 흡음 계수도 출력합니다.
