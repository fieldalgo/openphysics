# Changed

## English

- `simcase` Studio: **with PyAMG installed (`galerkin[amg]`), an order 2 CAD structural solve preconditions its iteration with AMG** (CAD document version 16 section 15.4). `simcase.solve_linear_elastic3d_p2` takes `preconditioner`, and `simcase.amg_available` tells whether PyAMG is installed. Which systems are iterated, the factorization fallback and its memory guard, and the acceptance of the result do not change. Bending and package models above the fallback's size are where AMG helps. Measured: a 263,016-unknown cantilever in 288 s and 1.7 GB, and a 514,227-unknown one in 873 s, both refused with the diagonal. The `CAD_STRUCTURE` `unsolved` refusal names the preconditioner in `params.preconditioner`. Without PyAMG it adds that installing PyAMG on the server may solve the system, so the same document can end differently on two servers.

## 한국어

- `simcase` Studio: **PyAMG(`galerkin[amg]`)가 설치되어 있으면 order 2 CAD 구조 풀이가 반복을 AMG로 전처리합니다**(CAD 문서 버전 16 15.4절). `simcase.solve_linear_elastic3d_p2`가 `preconditioner`를 받고, `simcase.amg_available`이 PyAMG 설치 여부를 알려 줍니다. 어떤 계를 반복할지, 인수분해 대체와 그 메모리 가드, 결과를 받아들이는 기준은 그대로입니다. AMG는 대체 크기를 넘는 굽힘·패키지 모델에서 도움이 됩니다. 측정에서 미지수 263,016인 외팔보가 288 s·1.7 GB, 514,227인 외팔보가 873 s에 풀렸고, 둘 다 대각 전처리로는 거부되었습니다. `CAD_STRUCTURE` `unsolved` 거부는 `params.preconditioner`에 전처리기를 밝힙니다. PyAMG가 없으면 서버에 PyAMG를 설치하면 풀릴 수 있다는 문장을 덧붙이므로, 같은 문서도 서버에 따라 결과가 다를 수 있습니다.
