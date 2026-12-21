# Changed

## English

- Tests: **R2 of the CAD coupling corpus compares the recorded current with the oracle's within 4 ulp (relative 4 times machine epsilon) instead of exactly.** The recorded value was computed on Linux; recomputed on macOS and Windows its last bit differs (23.017214130974246 against 23.017214130974242, 1 ulp), from their math libraries and SciPy's integration and root finding. The oracle itself is accurate to a relative 1e-13, far wider than 4 ulp. No other comparison changes.

## 한국어

- 시험: **CAD 연성 말뭉치의 R2는 기록된 전류를 오라클 값과 정확히 같은지가 아니라 4 ulp(기계 엡실론의 4배, 상대) 안에서 비교합니다.** 기록값은 Linux에서 계산한 것이고, macOS와 Windows에서 다시 계산하면 수학 라이브러리와 SciPy의 적분·근 찾기 차이로 끝 비트가 달라집니다(23.017214130974246 대 23.017214130974242, 1 ulp). 오라클 자체의 정확도는 상대 1e-13이므로 4 ulp보다 훨씬 넓습니다. 다른 비교는 바뀌지 않습니다.
