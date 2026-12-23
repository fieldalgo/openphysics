# Changed

## English

- `simcase`: **the `studio` extra now installs PyAMG through `galerkin[amg]`**, so a Studio server preconditions its order 2 CAD structural iteration with AMG without a separate install. Without PyAMG, bending and package models above the factorization's memory guard are refused with `CAD_STRUCTURE` `unsolved`. PyPI has no PyAMG wheel for Linux aarch64 or Windows ARM64, so the extra leaves it out there rather than building it from source; those servers keep the diagonal iteration and the refusal says installing PyAMG may solve the model. PyAMG is MIT licensed; the third-party page lists it under `simcase[studio]`. Order 1 studies never use AMG, so their records do not change.

## 한국어

- `simcase`: **`studio` extra가 이제 `galerkin[amg]`를 통해 PyAMG를 설치합니다**. 따로 설치하지 않아도 Studio 서버가 order 2 CAD 구조 반복을 AMG로 전처리합니다. PyAMG가 없으면 인수분해 메모리 가드를 넘는 굽힘·패키지 모델은 `CAD_STRUCTURE` `unsolved`로 거부됩니다. PyPI에는 Linux aarch64와 Windows ARM64용 PyAMG wheel이 없어서, 그 플랫폼에서는 소스 빌드 대신 이 의존성을 빼며, 해당 서버는 대각 반복을 유지하고 거부 메시지에 PyAMG를 설치하면 풀릴 수 있다고 적습니다. PyAMG는 MIT 라이선스이며 서드파티 페이지의 `simcase[studio]` 항목에 올렸습니다. order 1 연구는 AMG를 쓰지 않으므로 기록이 바뀌지 않습니다.
