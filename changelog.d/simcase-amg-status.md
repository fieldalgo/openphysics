# Fixed

## English

- `simcase`: **a PyAMG that is installed but does not load no longer ends a second-order CAD solve.** `simcase.amg_available()` used to look only for the package, so on a server whose PyAMG fails to import (a broken install, one built for another NumPy) the solve process crashed and the run ended with "The study worker did not finish". It now imports PyAMG and checks for the solver galerkin uses. When that fails, the iteration takes the diagonal preconditioner, and an order 2 `CAD_STRUCTURE` `unsolved` refusal says that PyAMG is installed but could not be loaded, with the error's type and first line. New `simcase.amg_status()` returns `{available, installed, reason}`. Without PyAMG nothing changes.

## 한국어

- `simcase`: **설치는 되어 있으나 불러오지 못하는 PyAMG가 더 이상 2차 CAD 풀이를 끝내지 않습니다.** `simcase.amg_available()`은 패키지가 있는지만 보았기 때문에, PyAMG를 import하지 못하는 서버(깨진 설치, 다른 NumPy용으로 빌드된 것)에서는 풀이 프로세스가 죽고 실행이 "The study worker did not finish"로 끝났습니다. 이제 PyAMG를 실제로 불러오고 galerkin이 쓰는 풀이기가 있는지 확인합니다. 실패하면 반복은 대각 전처리를 쓰고, order 2 `CAD_STRUCTURE` `unsolved` 거부는 PyAMG가 설치돼 있지만 불러오지 못했다는 것을 오류 종류와 첫 줄과 함께 알려 줍니다. 새 `simcase.amg_status()`는 `{available, installed, reason}`을 돌려줍니다. PyAMG가 없는 환경은 그대로입니다.
